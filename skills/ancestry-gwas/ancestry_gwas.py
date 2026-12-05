#!/usr/bin/env python3
"""ancestry-gwas: ancestry-PC-adjusted GWAS for mixed-ancestry cohorts.

Computes ancestry principal components with ancestry_pcs/ancestry_pcs.py:
  - QC with no pooled HWE filter
  - LD pruning
  - ancestry-adjusted (PC-Relate-style) relatedness filtering
  - PCA on unrelated samples, with relatives projected
Then it runs ClawBio gwas-pipe (PLINK2 QC + REGENIE) with PC1..PCk as covariates.

With --compare it also runs gwas-pipe without PCs and reports both. With --truth
(a truth_snps.tsv from a simulation) it scores false and true positives
against the known answer.

    python skills/ancestry-gwas/ancestry_gwas.py --demo --output /tmp/ancestry_gwas_demo
    python skills/ancestry-gwas/ancestry_gwas.py --bfile data/cohort --pheno pheno.txt \
        --trait Y --trait-type qt --output out --compare
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from clawbio.common.report import DISCLAIMER, generate_report_footer, generate_report_header, write_result_json
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.checksums import sha256_file

SKILL = "ancestry-gwas"
VERSION = "0.1.0"
SKILL_DIR = Path(__file__).resolve().parent
ROOT = SKILL_DIR.parents[1]
ANCESTRY_PCS = ROOT / "ancestry_pcs" / "ancestry_pcs.py"
COMPARE = ROOT / "ancestry_pcs" / "compare.py"
DEMO_DIR = ROOT / "ancestry_pcs" / "example_data"
GENOME_WIDE = 5e-8
CHI2_MEDIAN_1DF = stats.chi2.ppf(0.5, 1)


class InputError(Exception):
    """Bad user input: reported as a one-line error, exit code 2."""


class ToolError(Exception):
    """A required tool or a pipeline step failed: exit code 1."""


# --------------------------------------------------------------------------- checks

def gwas_pipe_path() -> Path:
    import clawbio

    path = Path(clawbio.__file__).parent / "skills" / "gwas-pipeline" / "gwas_pipeline.py"
    text = path.read_text()
    if "Columns are located by header name" not in text or "--cmd-timeout" not in text:
        raise ToolError("ClawBio gwas-pipe is missing the fixes in patches/. Run ./setup.sh first.")
    return path


def check_tools() -> None:
    missing = [t for t in ("plink2", "regenie") if shutil.which(t) is None]
    if missing:
        raise ToolError(f"Not on PATH: {', '.join(missing)}. Run ./setup.sh, then "
                        'export PATH="$PWD/tools/gwas-env/bin:$PATH".')


def validate_inputs(bfile: Path, pheno: Path, trait: str, truth: Path | None) -> pd.DataFrame:
    for ext in (".bed", ".bim", ".fam"):
        f = bfile.with_name(bfile.name + ext)
        if not f.is_file():
            raise InputError(f"Genotype file not found: {f} (--bfile takes the PLINK prefix, without .bed)")
        if f.stat().st_size == 0:
            raise InputError(f"Genotype file is empty: {f}")
    if not pheno.is_file():
        raise InputError(f"Phenotype file not found: {pheno}")
    if pheno.stat().st_size == 0:
        raise InputError(f"Phenotype file is empty: {pheno}")
    try:
        ph = pd.read_csv(pheno, sep=r"\s+")
    except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeDecodeError) as e:
        raise InputError(f"Phenotype file could not be read as a whitespace-delimited table: {e}") from None
    missing = [c for c in ("FID", "IID", trait) if c not in ph.columns]
    if missing:
        raise InputError(f"Phenotype file lacks column(s) {missing}; found {list(ph.columns)[:10]}. "
                         "Expected a header 'FID IID <trait>' (use --trait to name the trait column).")
    y = pd.to_numeric(ph[trait], errors="coerce")
    if y.notna().sum() < 50:
        raise InputError(f"Trait '{trait}' has {int(y.notna().sum())} numeric values; at least 50 are needed.")
    fam = pd.read_csv(bfile.with_name(bfile.name + ".fam"), sep=r"\s+", header=None, usecols=[1], dtype=str)
    overlap = len(set(fam[1]) & set(ph["IID"].astype(str)))
    if overlap < 50:
        raise InputError(f"Only {overlap} phenotype IIDs match the .fam file; at least 50 are needed.")
    if truth is not None and not truth.is_file():
        raise InputError(f"Truth file not found: {truth}")
    return ph


# --------------------------------------------------------------------------- steps

def run_cmd(cmd: list[str], log: list[str], cwd: Path) -> None:
    log.append(" ".join(shlex.quote(str(c)) for c in cmd))
    res = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        raise ToolError(f"Step failed (exit {res.returncode}): {log[-1]}\n"
                        f"{res.stdout[-2000:]}\n{res.stderr[-2000:]}")


def load_compare():
    spec = importlib.util.spec_from_file_location("ancestry_pcs_compare", COMPARE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def gwas_pipe(script: Path, bfile: Path, pheno: Path, trait: str, trait_type: str, covar: Path | None,
              out: Path, extra: str, log: list[str]) -> pd.DataFrame:
    if out.exists():
        shutil.rmtree(out)
    cmd = [sys.executable, script, "--bed", bfile, "--pheno", pheno, "--trait", trait,
           "--trait-type", trait_type, "--output", out]
    if covar is not None:
        cmd += ["--covar", covar]
    cmd += shlex.split(extra)
    run_cmd(cmd, log, out.parent)
    df = pd.read_csv(out / "tables" / "gwas_results.tsv", sep="\t")
    return pd.DataFrame({"ID": df["ID"].astype(str), "CHISQ": df["CHISQ"], "P": df["P"]})


def summarise(name: str, df: pd.DataFrame, n_pcs: int) -> dict:
    n = len(df)
    return {
        "run": name,
        "pcs_used": n_pcs,
        "variants_tested": n,
        "lambda_gc": round(float(np.median(df["CHISQ"]) / CHI2_MEDIAN_1DF), 4),
        "hits_p_5e-8": int((df["P"] < GENOME_WIDE).sum()),
        "hits_bonferroni": int((df["P"] < 0.05 / n).sum()) if n else 0,
    }


def qq_plot(results: dict[str, pd.DataFrame], dest: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colours = {"gwas_pipe_noPC": "#E69F00", "gwas_pipe_PC": "#009E73"}
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    for name, df in results.items():
        p = np.sort(df["P"].clip(lower=1e-300).to_numpy())
        exp = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p))
        ax.scatter(exp, -np.log10(p), s=4, color=colours.get(name, "grey"), label=name)
    lim = ax.get_xlim()[1]
    ax.plot([0, lim], [0, lim], "k--", lw=1)
    ax.set_xlabel("Expected -log10(P)")
    ax.set_ylabel("Observed -log10(P)")
    ax.set_title("QQ plot, all tested variants")
    ax.legend(markerscale=3)
    fig.tight_layout()
    fig.savefig(dest, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------- main run

def run(bfile: Path, pheno: Path, trait: str, output: Path, *, trait_type: str = "qt", n_pcs: int = 10,
        compare: bool = False, truth: Path | None = None, labels: Path | None = None,
        prune: str = "50 5 0.1", kinship: str = "pcrelate", gwas_args: str = "", demo: bool = False) -> dict:
    bfile, pheno, output = bfile.resolve(), pheno.resolve(), output.resolve()
    truth = truth.resolve() if truth else None
    labels = labels.resolve() if labels else None
    if not 1 <= n_pcs <= 20:
        raise InputError("--n-pcs must be between 1 and 20")
    validate_inputs(bfile, pheno, trait, truth)
    check_tools()
    script = gwas_pipe_path()

    output.mkdir(parents=True, exist_ok=True)
    for sub in ("figures", "tables"):
        (output / sub).mkdir(exist_ok=True)
    log: list[str] = []

    # 1. Ancestry PCs (deterministic: single-threaded PLINK2, fixed seed)
    pcs_dir = output / "pcs"
    if pcs_dir.exists():
        shutil.rmtree(pcs_dir)
    cmd = [sys.executable, ANCESTRY_PCS, "--bfile", bfile, "--out", pcs_dir, "--n-pcs", str(n_pcs),
           "--prune", prune, "--kinship", kinship, "--threads", "1", "--seed", "1"]
    if labels:
        cmd += ["--labels", labels]
    run_cmd(cmd, log, output)
    pcs_summary = json.loads((pcs_dir / "summary.json").read_text())

    # 2. GWAS with PCs (and, with --compare, without)
    cmp = load_compare()
    covar = cmp.covar_subset(pcs_dir, n_pcs, pcs_dir / f"covar_PC1-{n_pcs}.txt")
    runs = {}
    if compare:
        runs["gwas_pipe_noPC"] = gwas_pipe(script, bfile, pheno, trait, trait_type, None,
                                           output / "gwas_noPC", gwas_args, log)
    runs["gwas_pipe_PC"] = gwas_pipe(script, bfile, pheno, trait, trait_type, covar,
                                     output / "gwas_PC", gwas_args, log)

    # 3. Summaries, and scoring against a known truth when given
    rows = [summarise(name, df, 0 if name.endswith("noPC") else n_pcs) for name, df in runs.items()]
    if truth is not None:
        t = pd.read_csv(truth, sep="\t")
        common = set.intersection(*(set(df["ID"]) for df in runs.values()))
        t = t[t["ID"].isin(common)]
        for row in rows:
            row.update({f"truth_{k}": v for k, v in cmp.score(runs[row["run"]], t, len(common)).items()})
    table = pd.DataFrame(rows)
    table.to_csv(output / "tables" / "summary.tsv", sep="\t", index=False)
    shutil.copy(output / "gwas_PC" / "tables" / "gwas_results.tsv", output / "tables" / "gwas_results_PC.tsv")
    shutil.copy(pcs_dir / "pcs_covar.txt", output / "tables" / "ancestry_pcs.txt")

    # 4. Figures
    shutil.copy(pcs_dir / "pca.png", output / "figures" / "pca.png")
    qq_plot(runs, output / "figures" / "qq.png")

    # 5. Report and result.json
    pc_row = table[table["run"] == "gwas_pipe_PC"].iloc[0].to_dict()
    no_row = table[table["run"] == "gwas_pipe_noPC"].iloc[0].to_dict() if compare else None
    summary = {
        "n_samples": pcs_summary["n_samples_input"],
        "n_variants": pcs_summary["n_variants_input"],
        "n_pcs": n_pcs,
        "relatedness_method": pcs_summary["relatedness_method"],
        "n_related_pairs": pcs_summary["n_related_pairs"],
        "n_related_removed": pcs_summary["n_related_removed"],
        "n_variants_failing_pooled_hwe_1e-6": pcs_summary["n_variants_failing_pooled_hwe_1e-6"],
        "lambda_gc_with_pcs": pc_row["lambda_gc"],
        "hits_5e-8_with_pcs": pc_row["hits_p_5e-8"],
    }
    if no_row:
        summary |= {"lambda_gc_without_pcs": no_row["lambda_gc"], "hits_5e-8_without_pcs": no_row["hits_p_5e-8"]}
    if truth is not None:
        summary["false_positives_bonferroni_with_pcs"] = pc_row["truth_false_pos_bonferroni"]
        if no_row:
            summary["false_positives_bonferroni_without_pcs"] = no_row["truth_false_pos_bonferroni"]

    report = build_report(bfile, pheno, trait, n_pcs, pcs_summary, table, summary, compare, truth is not None, demo)
    (output / "report.md").write_text(report)
    write_result_json(output, SKILL, VERSION, summary,
                      {"runs": table.to_dict(orient="records"), "ancestry_pcs": pcs_summary},
                      input_checksum=sha256_file(bfile.with_name(bfile.name + ".bed")), status="ok", ok=True)

    # 6. Reproducibility bundle (written last)
    (output / "reproducibility").mkdir(exist_ok=True)
    (output / "reproducibility" / "pipeline_commands.sh").write_text(
        "#!/usr/bin/env bash\n# Every underlying command this run executed, in order\nset -euo pipefail\n"
        + "\n".join(log) + "\n")
    args: list = (["--demo"] if demo else
                  ["--bfile", ReproPath(bfile), "--pheno", ReproPath(pheno), "--trait", trait,
                   "--trait-type", trait_type] + (["--compare"] if compare else [])
                  + (["--truth", ReproPath(truth)] if truth else []))
    args += ["--n-pcs", str(n_pcs), "--output", ReproPath(output, anchor="output_dir")]
    write_portable_commands_sh(output, ReproCommand(
        script_path=Path("skills/ancestry-gwas/ancestry_gwas.py"), args=args,
        comment="Rerun this analysis from the clawbio-lab repository root (after ./setup.sh)",
        preflight=['export PATH="$CLAWBIO_ROOT/tools/gwas-env/bin:$PATH"']), repo_root=ROOT)
    write_environment_yml(output, "clawbio-ancestry-gwas",
                          pip_deps=["clawbio==0.7.1"],
                          conda_deps=["plink2=2.0.0b1.post4", "regenie=4.1.3.1", "numpy", "pandas", "scipy",
                                      "matplotlib"],
                          python_version="3.13", channels=["conda-forge", "bioconda"])
    write_checksums([output / "tables" / f for f in ("summary.tsv", "gwas_results_PC.tsv", "ancestry_pcs.txt")]
                    + [output / "gwas_noPC" / "tables" / "gwas_results.tsv"], output, anchor=output)
    return summary


def build_report(bfile, pheno, trait, n_pcs, pcs, table, summary, compare, has_truth, demo) -> str:
    md = [generate_report_header(
        "Ancestry-adjusted GWAS report", SKILL, VERSION,
        input_files=[bfile.with_name(bfile.name + e) for e in (".bed", ".bim", ".fam")] + [pheno],
        extra_metadata={"Trait": trait, "Ancestry PCs": f"PC1-PC{n_pcs}",
                        "Data": "synthetic demo cohort (no real people)" if demo else str(bfile)})]
    md += ["## Summary", ""]
    if compare:
        md.append(f"- **Without ancestry PCs:** λGC {summary['lambda_gc_without_pcs']}, "
                  f"{summary['hits_5e-8_without_pcs']} variants at P < 5e-8.")
    md.append(f"- **With PC1-PC{n_pcs}:** λGC {summary['lambda_gc_with_pcs']}, "
              f"{summary['hits_5e-8_with_pcs']} variants at P < 5e-8.")
    if has_truth:
        md.append(f"- **Against the known truth:** false genome-wide hits (Bonferroni) "
                  + (f"{summary['false_positives_bonferroni_without_pcs']} without PCs, " if compare else "")
                  + f"{summary['false_positives_bonferroni_with_pcs']} with PCs.")
    md += ["", "λGC near 1.0 means the test statistics are not inflated by population structure. "
           "Hits are statistical associations, not established causal variants.", ""]

    md += ["## Ancestry PCs", "",
           f"- Samples: {pcs['n_samples_input']:,}; variants: {pcs['n_variants_input']:,} "
           f"({pcs['n_variants_after_pruning']:,} after QC and LD pruning).",
           f"- No pooled HWE filter: a 1e-6 filter would have removed "
           f"{pcs['n_variants_failing_pooled_hwe_1e-6']:,} variants, mostly ancestry-informative ones.",
           f"- Relatedness ({pcs['relatedness_method']}): {pcs['n_related_pairs']} related pairs, "
           f"{pcs['n_related_removed']} people set aside before PCA and projected back afterwards; "
           f"median kinship among the rest {pcs['kinship_unrelated_median']}.",
           f"- Top eigenvalues: {', '.join(str(round(e, 1)) for e in pcs['eigenvalues'][:5])}.",
           "", "![Ancestry PCs](figures/pca.png)", ""]

    md += ["## GWAS runs", "", table.to_markdown(index=False), "",
           "![QQ plot](figures/qq.png)", ""]

    md += ["## Methods", "",
           "1. Ancestry PCs: `ancestry_pcs/ancestry_pcs.py`. PLINK2 QC (MAF ≥ 0.05, missingness ≤ 2%, "
           "no pooled HWE filter), LD pruning, PC-Relate-style kinship from ancestry-predicted allele "
           "frequencies (2nd-degree cutoff 0.0884), PCA on unrelated samples, projection of all samples.",
           "2. Association: ClawBio `gwas-pipe` (PLINK2 QC + REGENIE two-step), with the PCs passed through "
           "`--covar`" + (", run once with and once without the PCs." if compare else "."),
           "3. λGC is the median association χ² over the χ² median for 1 df (0.4549).",
           "", "Every underlying command is in `reproducibility/pipeline_commands.sh`; "
           "`reproducibility/commands.sh` reruns the whole skill.", ""]
    md.append(generate_report_footer())
    return "\n".join(md)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Ancestry-PC-adjusted GWAS (ClawBio gwas-pipe + ancestry PCs)")
    p.add_argument("--bfile", help="PLINK 1 binary prefix (.bed/.bim/.fam)")
    p.add_argument("--input", dest="bfile_alias", help="Alias for --bfile")
    p.add_argument("--pheno", help="Phenotype file with header 'FID IID <trait> ...'")
    p.add_argument("--trait", default="Y", help="Trait column name (default Y)")
    p.add_argument("--trait-type", choices=["qt", "bt"], default="qt", help="qt = quantitative, bt = binary")
    p.add_argument("--output", required=True, help="Output directory")
    p.add_argument("--n-pcs", type=int, default=10, help="Number of ancestry PCs to adjust for (default 10)")
    p.add_argument("--compare", action="store_true", help="Also run the GWAS without PCs and compare")
    p.add_argument("--truth", help="Optional truth_snps.tsv (simulations): score false/true positives")
    p.add_argument("--labels", help="Optional TSV with IID and 'population' column, to colour the PCA plot")
    p.add_argument("--prune", default="50 5 0.1", help="LD pruning: window step r2 (default '50 5 0.1')")
    p.add_argument("--kinship", choices=["pcrelate", "king"], default="pcrelate")
    p.add_argument("--gwas-args", default="",
                   help="Extra gwas-pipe options, e.g. '--step1-bsize 1000 --cmd-timeout 3600'")
    p.add_argument("--demo", action="store_true", help="Run on the bundled synthetic cohort")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    a = parse_args(argv)
    try:
        if a.demo:
            summary = run(DEMO_DIR / "cohort", DEMO_DIR / "pheno.txt", "Y", Path(a.output), trait_type="qt",
                          n_pcs=a.n_pcs, compare=True, truth=DEMO_DIR / "truth_snps.tsv",
                          labels=DEMO_DIR / "truth_samples.tsv", demo=True)
        else:
            bfile = a.bfile or a.bfile_alias
            if not bfile or not a.pheno:
                raise InputError("--bfile and --pheno are required (or use --demo)")
            summary = run(Path(bfile), Path(a.pheno), a.trait, Path(a.output), trait_type=a.trait_type,
                          n_pcs=a.n_pcs, compare=a.compare, truth=Path(a.truth) if a.truth else None,
                          labels=Path(a.labels) if a.labels else None, prune=a.prune, kinship=a.kinship,
                          gwas_args=a.gwas_args)
    except InputError as e:
        print(f"Input error: {e}", file=sys.stderr)
        return 2
    except ToolError as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2))
    print(f"\nReport: {Path(a.output).resolve() / 'report.md'}")
    print(f"\n{DISCLAIMER}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
