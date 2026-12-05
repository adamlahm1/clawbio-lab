#!/usr/bin/env python3
"""Run a GWAS with and without ancestry PCs and score each run against simulation truth.

Four runs on the same genotypes and trait:
  glm_noPC     PLINK2 linear regression, no covariates
  glm_PC       PLINK2 linear regression, PC1..PCk as covariates
  regenie_noPC ClawBio gwas-pipe (PLINK2 QC + REGENIE), no covariates
  regenie_PC   ClawBio gwas-pipe, PC1..PCk as covariates

Scoring uses only the variants tested in every run. On null variants (no true
effect: non-causal, and with real genotypes also not near a causal variant) it reports genomic inflation (lambda GC), false
positives at a Bonferroni and a 1e-5 threshold, and the rank correlation
between the association statistic and the variant's Fst (residual
stratification: with ancestry fully controlled it should be near 0). On
causal variants it reports how many reach Bonferroni significance.

Outputs (in --out): comparison.tsv, comparison.md, qq.png, chisq_vs_fst.png,
and one folder per run.
"""
from __future__ import annotations

import argparse
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CHI2_MEDIAN_1DF = stats.chi2.ppf(0.5, 1)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sim", required=True, help="Simulation directory (cohort.*, pheno.txt, truth_snps.tsv)")
    p.add_argument("--pcs", required=True, help="ancestry_pcs.py output directory")
    p.add_argument("--out", required=True)
    p.add_argument("--n-pcs", type=int, default=10, help="How many PCs to use as covariates")
    p.add_argument("--gwas-pipeline", required=True, help="Path to ClawBio's gwas_pipeline.py")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--gwas-args", default="",
                   help="Extra options for gwas-pipe, identical in both REGENIE runs (e.g. '--step1-bsize 1000')")
    return p.parse_args()


def run(cmd: list[str], log: list[str], cwd: Path) -> None:
    log.append(" ".join(shlex.quote(c) for c in cmd))
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"Command failed: {log[-1]}\n{res.stdout[-3000:]}\n{res.stderr[-3000:]}")


def covar_subset(pcs_dir: Path, n_pcs: int, dest: Path) -> Path:
    cov = pd.read_csv(pcs_dir / "pcs_covar.txt", sep=" ")
    cov = cov[["FID", "IID", *[f"PC{i + 1}" for i in range(n_pcs)]]]
    cov.to_csv(dest, sep=" ", index=False)
    return dest


def plink_glm(sim: Path, out: Path, covar: Path | None, threads: int, log: list[str]) -> pd.DataFrame:
    out.mkdir(parents=True, exist_ok=True)
    cmd = ["plink2", "--bfile", str(sim / "cohort"), "--pheno", str(sim / "pheno.txt"), "--pheno-name", "Y",
           "--glm", "hide-covar", "allow-no-covars", "--threads", str(threads), "--out", str(out / "glm")]
    if covar:
        cmd[cmd.index("--glm"):cmd.index("--glm")] = ["--covar", str(covar), "--covar-variance-standardize"]
    run(cmd, log, out)
    df = pd.read_csv(out / "glm.Y.glm.linear", sep="\t")
    df = df[df["TEST"] == "ADD"]
    return pd.DataFrame({"ID": df["ID"], "CHISQ": df["T_STAT"] ** 2, "P": df["P"]})


def regenie_pipe(sim: Path, out: Path, covar: Path | None, script: str, log: list[str],
                 extra: str = "") -> pd.DataFrame:
    if out.exists():
        shutil.rmtree(out)
    cmd = [sys.executable, script, "--bed", str(sim / "cohort"), "--pheno", str(sim / "pheno.txt"),
           "--trait", "Y", "--trait-type", "qt", "--output", str(out)]
    if covar:
        cmd += ["--covar", str(covar)]
    cmd += shlex.split(extra)
    run(cmd, log, out.parent)
    df = pd.read_csv(out / "tables" / "gwas_results.tsv", sep="\t")
    return pd.DataFrame({"ID": df["ID"].astype(str), "CHISQ": df["CHISQ"], "P": df["P"]})


def null_mask(truth: pd.DataFrame) -> pd.Series:
    """Variants with no true effect. Real genotypes have LD, so truth_snps.tsv may carry a
    `null` column excluding variants near a causal one; otherwise every non-causal variant is null."""
    return truth["null"] == 1 if "null" in truth.columns else truth["causal"] == 0


def score(df: pd.DataFrame, truth: pd.DataFrame, n_tested: int) -> dict:
    d = truth.merge(df, on="ID")
    null, causal = d[null_mask(d)], d[d["causal"] == 1]
    bonf = 0.05 / n_tested
    rho = stats.spearmanr(null["CHISQ"], null["fst"]).statistic
    return {
        "variants_scored": len(d),
        "lambda_gc_null": round(float(np.median(null["CHISQ"]) / CHI2_MEDIAN_1DF), 4),
        "false_pos_bonferroni": int((null["P"] < bonf).sum()),
        "false_pos_p1e-5": int((null["P"] < 1e-5).sum()),
        "causal_found_bonferroni": int((causal["P"] < bonf).sum()),
        "causal_total": len(causal),
        "spearman_chisq_vs_fst_null": round(float(rho), 4),
    }


def main() -> None:
    a = parse_args()
    sim, pcs, out = Path(a.sim).resolve(), Path(a.pcs).resolve(), Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    a.gwas_pipeline = str(Path(a.gwas_pipeline).resolve())
    log: list[str] = []
    covar = covar_subset(pcs, a.n_pcs, out / f"covar_PC1-{a.n_pcs}.txt")

    results = {
        "glm_noPC": plink_glm(sim, out / "glm_noPC", None, a.threads, log),
        "glm_PC": plink_glm(sim, out / "glm_PC", covar, a.threads, log),
        "regenie_noPC": regenie_pipe(sim, out / "regenie_noPC", None, a.gwas_pipeline, log, a.gwas_args),
        "regenie_PC": regenie_pipe(sim, out / "regenie_PC", covar, a.gwas_pipeline, log, a.gwas_args),
    }

    truth = pd.read_csv(sim / "truth_snps.tsv", sep="\t")
    common = set.intersection(*(set(r["ID"]) for r in results.values()))
    truth = truth[truth["ID"].isin(common)]
    rows = []
    for name, df in results.items():
        rows.append({"run": name, **score(df, truth, len(common))})
    table = pd.DataFrame(rows)
    table.to_csv(out / "comparison.tsv", sep="\t", index=False)

    with open(out / "comparison.md", "w") as fh:
        fh.write(f"Variants tested in every run: {len(common)}; Bonferroni threshold 0.05/{len(common)} "
                 f"= {0.05 / len(common):.2e}; PCs used: PC1-PC{a.n_pcs}\n\n")
        fh.write(table.to_markdown(index=False) + "\n")

    plots(results, truth, out)
    (out / "commands.sh").write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + "\n".join(log) + "\n")
    print(table.to_string(index=False))


def plots(results: dict[str, pd.DataFrame], truth: pd.DataFrame, out: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colours = {"glm_noPC": "#D55E00", "glm_PC": "#0072B2", "regenie_noPC": "#E69F00", "regenie_PC": "#009E73"}
    null_ids = set(truth.loc[null_mask(truth), "ID"])

    fig, ax = plt.subplots(figsize=(6, 6))
    for name, df in results.items():
        p = np.sort(df.loc[df["ID"].isin(null_ids), "P"].clip(lower=1e-300).to_numpy())
        exp = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p))
        ax.scatter(exp, -np.log10(p), s=4, color=colours[name], label=name)
    lim = ax.get_xlim()[1]
    ax.plot([0, lim], [0, lim], "k--", lw=1)
    ax.set_xlabel("Expected -log10(P)"); ax.set_ylabel("Observed -log10(P)")
    ax.set_title("QQ plot, non-causal variants only"); ax.legend(markerscale=3)
    fig.tight_layout(); fig.savefig(out / "qq.png", dpi=150); plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(18, 4.5), sharey=True)
    for ax, (name, df) in zip(axes, results.items()):
        d = truth.merge(df, on="ID")
        n = d[null_mask(d)]
        c = d[d["causal"] == 1]
        ax.scatter(n["fst"], n["CHISQ"], s=3, alpha=0.4, color="grey", label="non-causal")
        ax.scatter(c["fst"], c["CHISQ"], s=14, color=colours[name], label="causal")
        ax.set_yscale("log"); ax.set_xlabel("Variant Fst between source populations")
        ax.set_title(name); ax.grid(alpha=0.3)
    axes[0].set_ylabel("Association chi-squared"); axes[0].legend()
    fig.tight_layout(); fig.savefig(out / "chisq_vs_fst.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
