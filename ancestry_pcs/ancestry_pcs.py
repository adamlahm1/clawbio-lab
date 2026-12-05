#!/usr/bin/env python3
"""Compute ancestry principal components for use as GWAS covariates.

Steps (all with PLINK2):
  1. Variant/sample QC for PCA: --maf, --geno, --mind. No Hardy-Weinberg filter:
     in a cohort that pools several ancestries, HWE tests fail at exactly the
     variants that differ between ancestries (the Wahlund effect), which are
     the variants PCA needs. The number such a filter would remove is reported.
  2. LD pruning (--indep-pairwise) so PCs reflect genome-wide ancestry rather
     than a few high-LD regions.
  3. Relatedness filtering. Close relatives create their own PCs if left in.
     Default (--kinship pcrelate): ancestry-adjusted kinship in the style of
     PC-Relate (Conomos et al. 2016). Each person's expected allele frequency
     is predicted from their ancestry PCs, and kinship is measured against
     that, so shared ancestry is not mistaken for family. Optional
     (--kinship king): PLINK2 KING-robust, which assumes one homogeneous
     population; on pooled multi-ancestry variant sets it inflates kinship
     (in 1000 Genomes it flagged 30% of people as relatives).
  4. PCA on the unrelated, pruned set, saving per-allele weights.
  5. Projection of every sample, relatives included, onto those weights
     (--score), so all samples get PCs on one scale.

Outputs (in --out directory):
  pcs_covar.txt      FID IID PC1..PCk for every sample (REGENIE/PLINK covariate format)
  eigenval.tsv       eigenvalue and % variance per PC (of the unrelated PCA)
  related_removed.txt samples excluded from PCA fitting (projected afterwards)
  related_pairs.tsv  pairs with kinship above the cutoff, with the estimate
  pca.png            PC1/PC2, PC2/PC3 and scree, coloured by --labels if given
  summary.json       counts at each step, parameters and tool versions
  logs/              PLINK2 logs; commands.sh lists every command run
"""
from __future__ import annotations

import argparse
import json
import shlex
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bfile", required=True, help="PLINK 1 binary prefix")
    p.add_argument("--out", required=True, help="Output directory")
    p.add_argument("--n-pcs", type=int, default=10)
    p.add_argument("--maf", type=float, default=0.05)
    p.add_argument("--geno", type=float, default=0.02)
    p.add_argument("--mind", type=float, default=0.02)
    p.add_argument("--prune", default="50 5 0.1", help="--indep-pairwise window step r2")
    p.add_argument("--kinship", choices=["pcrelate", "king"], default="pcrelate",
                   help="Relatedness estimator (see above)")
    p.add_argument("--king-cutoff", type=float, default=0.0884,
                   help="Kinship above which one of a pair is removed (0.0884 = 2nd degree)")
    p.add_argument("--labels", help="Optional TSV with IID and a label column, used only to colour the plot")
    p.add_argument("--label-col", default="population")
    p.add_argument("--threads", type=int, default=1, help="Threads for PLINK2 (1 = deterministic)")
    p.add_argument("--seed", type=int, default=1, help="PLINK2 --seed")
    return p.parse_args()


class Runner:
    def __init__(self, out: Path, threads: int, seed: int):
        self.out, self.logs = out, out / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.plink2 = shutil.which("plink2")
        if not self.plink2:
            raise SystemExit("plink2 not found on PATH")
        self.common = ["--threads", str(threads), "--seed", str(seed)]
        self.commands: list[str] = []

    def plink(self, *args: str) -> None:
        cmd = ["plink2", *args, *self.common]
        self.commands.append(" ".join(shlex.quote(c) for c in cmd))
        res = subprocess.run([self.plink2, *cmd[1:]], cwd=self.out, capture_output=True, text=True)
        if res.returncode != 0:
            raise SystemExit(f"PLINK2 failed: {' '.join(cmd)}\n{res.stdout[-2000:]}\n{res.stderr[-2000:]}")


def count_lines(path: Path, header: bool = False) -> int:
    with open(path) as fh:
        return sum(1 for _ in fh) - int(header)


def main() -> None:
    a = parse_args()
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    bfile = str(Path(a.bfile).resolve())
    r = Runner(out, a.threads, a.seed)
    L = "logs/"
    s: dict = {"params": {k: v for k, v in vars(a).items() if k not in ("bfile", "out", "labels")}}
    s["n_samples_input"] = count_lines(Path(bfile + ".fam"))
    s["n_variants_input"] = count_lines(Path(bfile + ".bim"))

    # 1. QC
    r.plink("--bfile", bfile, "--maf", str(a.maf), "--geno", str(a.geno), "--mind", str(a.mind),
            "--make-bed", "--out", L + "qc")
    s["n_samples_after_qc"] = count_lines(out / "logs/qc.fam")
    s["n_variants_after_qc"] = count_lines(out / "logs/qc.bim")
    # What a pooled HWE filter (as in gwas-pipe's default 1e-6) would have removed
    r.plink("--bfile", L + "qc", "--hardy", "--out", L + "hwe")
    hwe = pd.read_csv(out / "logs/hwe.hardy", sep="\t")
    s["n_variants_failing_pooled_hwe_1e-6"] = int((hwe["P"] < 1e-6).sum())

    # 2. LD pruning
    r.plink("--bfile", L + "qc", "--indep-pairwise", *a.prune.split(), "--out", L + "prune")
    s["n_variants_after_pruning"] = count_lines(out / "logs/prune.prune.in")

    # 3. Relatedness
    s["relatedness_method"] = a.kinship
    if a.kinship == "king":
        r.plink("--bfile", L + "qc", "--extract", L + "prune.prune.in", "--king-cutoff", str(a.king_cutoff),
                "--out", L + "king")
        shutil.copy(out / "logs/king.king.cutoff.in.id", out / "logs/unrelated.id")
        removed = pd.read_csv(out / "logs/king.king.cutoff.out.id", sep=r"\s+")
        pairs = pd.DataFrame(columns=["IID1", "IID2", "KINSHIP"])
    else:
        r.plink("--bfile", L + "qc", "--extract", L + "prune.prune.in", "--make-bed", "--out", L + "pruned")
        r.plink("--bfile", L + "pruned", "--pca", str(a.n_pcs), "--out", L + "pca_all")
        fam = pd.read_csv(out / "logs/pruned.fam", sep=r"\s+", header=None, usecols=[0, 1], names=["FID", "IID"])
        pcs_all = pd.read_csv(out / "logs/pca_all.eigenvec", sep="\t")
        pc_mat = pcs_all.set_index(pcs_all.columns[1]).loc[fam["IID"], [f"PC{i + 1}" for i in range(a.n_pcs)]].to_numpy()
        kin = pcrelate_kinship(read_bed(out / "logs/pruned.bed", len(fam), count_lines(out / "logs/pruned.bim")), pc_mat)
        iu = np.triu_indices(len(fam), 1)
        hit = kin[iu] > a.king_cutoff
        pairs = pd.DataFrame({"IID1": fam["IID"].to_numpy()[iu[0][hit]], "IID2": fam["IID"].to_numpy()[iu[1][hit]],
                              "KINSHIP": np.round(kin[iu][hit], 4)})
        drop = greedy_remove(pairs)
        removed = fam[fam["IID"].isin(drop)].rename(columns={"FID": "#FID"})
        fam[~fam["IID"].isin(drop)].rename(columns={"FID": "#FID"}).to_csv(
            out / "logs/unrelated.id", sep="\t", index=False)
        off = kin[iu]
        s["kinship_unrelated_median"] = round(float(np.median(off)), 4)
    removed.to_csv(out / "related_removed.txt", sep="\t", index=False)
    pairs.sort_values(["IID1", "IID2"]).to_csv(out / "related_pairs.tsv", sep="\t", index=False)
    s["n_related_pairs"] = len(pairs)
    s["n_unrelated_for_pca"] = count_lines(out / "logs/unrelated.id", header=True)
    s["n_related_removed"] = len(removed)

    # 4. PCA on unrelated, pruned set, with allele weights and frequencies for projection
    r.plink("--bfile", L + "qc", "--extract", L + "prune.prune.in", "--keep", L + "unrelated.id",
            "--freq", "counts", "--pca", str(a.n_pcs), "allele-wts", "--out", L + "pca")
    eigval = np.loadtxt(out / "logs/pca.eigenval")

    # 5. Project all samples
    wts_header = (out / "logs/pca.eigenvec.allele").open().readline().lstrip("#").split()
    allele_col = wts_header.index("A1") + 1
    first_pc_col = wts_header.index("PC1") + 1
    r.plink("--bfile", L + "qc", "--extract", L + "prune.prune.in",
            "--read-freq", L + "pca.acount",
            "--score", L + "pca.eigenvec.allele", "2", str(allele_col), "header-read",
            "no-mean-imputation", "variance-standardize",
            "--score-col-nums", f"{first_pc_col}-{first_pc_col + a.n_pcs - 1}",
            "--out", L + "proj")
    sc = pd.read_csv(out / "logs/proj.sscore", sep="\t")
    sc = sc.rename(columns={"#FID": "FID", "#IID": "IID"})
    if "FID" not in sc.columns:
        sc.insert(0, "FID", sc["IID"])
    pc_cols = [c for c in sc.columns if c.endswith("_AVG")][: a.n_pcs]
    cov = sc[["FID", "IID", *pc_cols]].copy()
    cov.columns = ["FID", "IID", *[f"PC{i + 1}" for i in range(a.n_pcs)]]
    # Standardise each PC (scale is arbitrary; makes the covariate file readable)
    for c in cov.columns[2:]:
        cov[c] = ((cov[c] - cov[c].mean()) / cov[c].std()).round(6)
    cov.to_csv(out / "pcs_covar.txt", sep=" ", index=False)

    # Projection should reproduce the fitted PCs for the unrelated samples (sign may flip)
    ev = pd.read_csv(out / "logs/pca.eigenvec", sep="\t").rename(columns={"#FID": "FID", "#IID": "IID"})
    m = ev.merge(cov, on="IID", suffixes=("_fit", ""))
    s["projection_vs_fit_abs_corr"] = {f"PC{i + 1}": round(abs(float(np.corrcoef(m[f"PC{i + 1}_fit"], m[f"PC{i + 1}"])[0, 1])), 6)
                                       for i in range(a.n_pcs)}

    pct = 100 * eigval / eigval.sum()
    pd.DataFrame({"PC": [f"PC{i + 1}" for i in range(len(eigval))], "eigenvalue": eigval.round(6),
                  "pct_of_top_k": pct.round(3)}).to_csv(out / "eigenval.tsv", sep="\t", index=False)
    s["eigenvalues"] = [round(float(x), 6) for x in eigval]

    plot(out, cov, removed, eigval, a.labels, a.label_col)

    ver = subprocess.run([r.plink2, "--version"], capture_output=True, text=True).stdout.strip()
    s["plink2_version"] = ver
    (out / "summary.json").write_text(json.dumps(s, indent=2) + "\n")
    (out / "commands.sh").write_text("#!/usr/bin/env bash\n# Run from the output directory\nset -euo pipefail\n"
                                     + "\n".join(r.commands) + "\n")
    print(json.dumps({k: v for k, v in s.items() if k.startswith("n_")}, indent=2))


def read_bed(path: Path, n: int, m: int) -> np.ndarray:
    """PLINK 1 .bed -> (n samples, m variants) float32 counts of the .bim A1 allele, NaN = missing."""
    bpv = (n + 3) // 4
    raw = np.fromfile(path, dtype=np.uint8, offset=3).reshape(m, bpv)
    lut = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float32)
    codes = np.stack([(raw >> s) & 0b11 for s in (0, 2, 4, 6)], axis=2).reshape(m, bpv * 4)[:, :n]
    return lut[codes].T


def pcrelate_kinship(G: np.ndarray, pcs: np.ndarray) -> np.ndarray:
    """Ancestry-adjusted kinship (PC-Relate style, Conomos et al. 2016).

    mu_is = individual-specific allele frequency, from a linear regression of
    genotype on ancestry PCs; kinship_ij = sum_s (g_is - 2mu_is)(g_js - 2mu_js)
    / (4 sum_s sqrt(mu_is(1-mu_is) mu_js(1-mu_js))). Missing genotypes are
    left out of both sums.
    """
    G = G.astype(np.float64)
    obs = ~np.isnan(G)
    col_mean = np.nanmean(G, axis=0)
    G_filled = np.where(obs, G, col_mean)
    X = np.column_stack([np.ones(len(pcs)), pcs])
    beta, *_ = np.linalg.lstsq(X, G_filled, rcond=None)
    mu = np.clip(X @ beta / 2, 0.005, 0.995)
    R = np.where(obs, G - 2 * mu, 0.0)
    S = np.where(obs, np.sqrt(mu * (1 - mu)), 0.0)
    return (R @ R.T) / (4 * (S @ S.T))


def greedy_remove(pairs: pd.DataFrame) -> list[str]:
    """Drop as few samples as possible so no related pair remains: repeatedly remove the
    sample in the most pairs (ties broken by ID, so the result is deterministic)."""
    edges = {tuple(sorted(e)) for e in zip(pairs["IID1"], pairs["IID2"])}
    dropped: list[str] = []
    while edges:
        deg: dict[str, int] = {}
        for x, y in edges:
            deg[x] = deg.get(x, 0) + 1
            deg[y] = deg.get(y, 0) + 1
        worst = max(sorted(deg), key=lambda k: deg[k])
        dropped.append(worst)
        edges = {e for e in edges if worst not in e}
    return dropped


def plot(out: Path, cov: pd.DataFrame, removed: pd.DataFrame, eigval: np.ndarray,
         labels_path: str | None, label_col: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    df = cov.copy()
    df["label"] = "sample"
    if labels_path:
        lab = pd.read_csv(labels_path, sep="\t")[["IID", label_col]]
        df = df.merge(lab, on="IID", how="left")
        df["label"] = df[label_col].fillna("unknown")
    rem_col = "IID" if "IID" in removed.columns else removed.columns[-1]
    df["related"] = df["IID"].isin(removed[rem_col])
    palette = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442"]
    cats = sorted(df["label"].unique())
    colours = {c: palette[i % len(palette)] for i, c in enumerate(cats)}

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    for ax, (x, y) in zip(axes[:2], [("PC1", "PC2"), ("PC2", "PC3")]):
        for c in cats:
            d = df[(df["label"] == c) & ~df["related"]]
            ax.scatter(d[x], d[y], s=8, alpha=0.6, color=colours[c], label=c)
        d = df[df["related"]]
        ax.scatter(d[x], d[y], s=28, marker="x", color="black", label="relative (projected)")
        ax.set_xlabel(x); ax.set_ylabel(y); ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8, markerscale=1.5)
    axes[2].bar(range(1, len(eigval) + 1), eigval, color="#0072B2")
    axes[2].set_xlabel("PC"); axes[2].set_ylabel("Eigenvalue"); axes[2].set_title("Scree")
    axes[2].set_xticks(range(1, len(eigval) + 1))
    fig.suptitle("Ancestry PCs (fit on unrelated samples, relatives projected)")
    fig.tight_layout()
    fig.savefig(out / "pca.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
