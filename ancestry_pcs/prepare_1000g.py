#!/usr/bin/env python3
"""Build a semi-synthetic GWAS dataset from real 1000 Genomes genotypes.

Genotypes are real: 1000 Genomes Phase 3 (2,504 people, 26 populations,
5 super-populations, GRCh37). 1000 Genomes has no trait measurements, so the
trait is simulated on top of the real genotypes, exactly as in simulate.py:

  y = genetic + confounder + noise (each standardised)

* genetic: --n-causal real SNPs (MAF >= 0.05) with N(0, 1) effects, explaining --h2.
* confounder: a non-genetic shift by super-population (--confounder-shift),
  explaining --confounder-var. It stands in for environment, diet, healthcare
  access or recruitment site differing between groups.

Because the genotypes carry real linkage disequilibrium, variants close to a
causal SNP are genuinely associated. truth_snps.tsv therefore has a `null`
column: 1 only for non-causal variants more than --null-window bp from every
causal SNP. Only those are counted as false positives.

Writes the same files as simulate.py, so ancestry_pcs.py and compare.py run unchanged:
  cohort.bed/.bim/.fam, pheno.txt, truth_samples.tsv, truth_snps.tsv, simulation.json
plus inputs.sha256 (checksums of the downloaded 1000 Genomes files used).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--raw", required=True, help="Folder with chr<N>.vcf.gz and the 1000 Genomes .panel file")
    p.add_argument("--out", required=True)
    p.add_argument("--chroms", type=int, nargs="+", default=list(range(15, 23)))
    p.add_argument("--maf", type=float, default=0.01, help="Keep SNPs at or above this pooled MAF")
    p.add_argument("--seed", type=int, default=20261205)
    p.add_argument("--n-causal", type=int, default=100)
    p.add_argument("--h2", type=float, default=0.25)
    p.add_argument("--confounder-var", type=float, default=0.15)
    p.add_argument("--confounder-shift", default='{"AFR": 1.0, "AMR": 0.5, "EAS": -1.0, "EUR": 0.0, "SAS": -0.5}',
                   help="JSON: non-genetic shift per super-population")
    p.add_argument("--null-window", type=int, default=1_000_000)
    p.add_argument("--threads", type=int, default=4, help="PLINK2 threads for VCF conversion (deterministic)")
    return p.parse_args()


def plink(*args: str, cwd: Path) -> None:
    res = subprocess.run([shutil.which("plink2"), *args], cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        raise SystemExit(f"plink2 {' '.join(args)}\n{res.stdout[-3000:]}")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    a = parse_args()
    raw, out = Path(a.raw).resolve(), Path(a.out).resolve()
    tmp = out / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    panel_path = next(raw.glob("*.panel"))
    vcfs = [raw / f"chr{c}.vcf.gz" for c in a.chroms]

    # 1. Biallelic SNPs, unique IDs (chr:pos:ref:alt), pooled MAF filter, per chromosome
    for c, vcf in zip(a.chroms, vcfs):
        plink("--vcf", str(vcf), "--snps-only", "just-acgt", "--max-alleles", "2",
              "--set-all-var-ids", "@:#:$r:$a", "--new-id-max-allele-len", "1", "missing",
              "--rm-dup", "exclude-all", "--maf", str(a.maf), "--threads", str(a.threads),
              "--make-pgen", "--out", f"chr{c}", cwd=tmp)
    (tmp / "merge.txt").write_text("\n".join(f"chr{c}" for c in a.chroms[1:]) + "\n")
    plink("--pfile", f"chr{a.chroms[0]}", "--pmerge-list", "merge.txt", "pfile",
          "--threads", str(a.threads), "--make-bed", "--out", str(out / "cohort"), cwd=tmp)
    for ext in (".pgen", ".pvar", ".psam"):  # --pmerge-list also leaves a merged PLINK 2 fileset
        (out / f"cohort{ext}").unlink(missing_ok=True)

    # 2. Samples
    fam = pd.read_csv(out / "cohort.fam", sep=r"\s+", header=None, usecols=[0, 1], names=["FID", "IID"])
    panel = pd.read_csv(panel_path, sep="\t", usecols=["sample", "pop", "super_pop"])
    samples = fam.merge(panel.rename(columns={"sample": "IID"}), on="IID", how="left", validate="1:1")
    if samples["super_pop"].isna().any():
        raise SystemExit("Some samples are missing from the panel file")
    samples = samples.rename(columns={"super_pop": "population"})
    samples["sib_pair"] = "NA"
    samples[["IID", "population", "pop", "sib_pair"]].to_csv(out / "truth_samples.tsv", sep="\t", index=False)

    # 3. Per-super-population allele frequencies -> Fst (Nei's Gst over the five groups)
    freqs = {}
    for sp in SUPERPOPS:
        samples.loc[samples["population"] == sp, ["FID", "IID"]].to_csv(tmp / f"{sp}.keep", sep="\t",
                                                                         index=False, header=False)
        plink("--bfile", str(out / "cohort"), "--keep", f"{sp}.keep", "--freq", "--threads", str(a.threads),
              "--out", f"freq_{sp}", cwd=tmp)
        f = pd.read_csv(tmp / f"freq_{sp}.afreq", sep="\t")
        freqs[sp] = f["ALT_FREQS"].to_numpy()
    bim = pd.read_csv(out / "cohort.bim", sep="\t", header=None, names=["CHR", "ID", "CM", "POS", "A1", "A2"])
    fmat = np.vstack([freqs[sp] for sp in SUPERPOPS])
    pbar = fmat.mean(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        fst = np.where(pbar * (1 - pbar) > 0, fmat.var(0) / (pbar * (1 - pbar)), 0.0)

    # 4. Causal SNPs: random, pooled MAF >= 0.05
    rng = np.random.default_rng(a.seed)
    plink("--bfile", str(out / "cohort"), "--freq", "--threads", str(a.threads), "--out", "freq_all", cwd=tmp)
    alt = pd.read_csv(tmp / "freq_all.afreq", sep="\t")["ALT_FREQS"].to_numpy()
    maf = np.minimum(alt, 1 - alt)
    eligible = np.flatnonzero(maf >= 0.05)
    causal_idx = np.sort(rng.choice(eligible, a.n_causal, replace=False))
    beta = np.zeros(len(bim))
    beta[causal_idx] = rng.normal(0, 1, a.n_causal)
    (tmp / "causal.txt").write_text("\n".join(bim["ID"].iloc[causal_idx]) + "\n")
    # Dosage of the .bim A1 allele, so beta refers to the same allele as the GWAS output
    a1 = bim.iloc[causal_idx][["ID", "A1"]]
    a1.to_csv(tmp / "causal_a1.txt", sep="\t", index=False, header=False)
    plink("--bfile", str(out / "cohort"), "--extract", "causal.txt", "--export", "A", "--export-allele",
          "causal_a1.txt", "--threads", str(a.threads), "--out", "causal", cwd=tmp)
    raw_g = pd.read_csv(tmp / "causal.raw", sep="\t")
    gcols = [c for c in raw_g.columns if c not in ("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")]
    G = raw_g[gcols].to_numpy(dtype=float)
    G = np.where(np.isnan(G), np.nanmean(G, axis=0), G)
    id_order = [c.rsplit("_", 1)[0] for c in gcols]
    b = pd.Series(beta, index=bim["ID"]).loc[id_order].to_numpy()
    genetic = G @ b

    shifts = json.loads(a.confounder_shift)
    pop_by_iid = samples.set_index("IID")["population"]
    confounder = pop_by_iid.loc[raw_g["IID"]].map(shifts).to_numpy(dtype=float)

    def standardise(x: np.ndarray) -> np.ndarray:
        return (x - x.mean()) / x.std()

    noise = rng.normal(0, 1, len(G))
    y = (np.sqrt(a.h2) * standardise(genetic) + np.sqrt(a.confounder_var) * standardise(confounder)
         + np.sqrt(1 - a.h2 - a.confounder_var) * noise)
    pd.DataFrame({"FID": raw_g["FID"], "IID": raw_g["IID"], "Y": np.round(y, 6)}).to_csv(
        out / "pheno.txt", sep=" ", index=False)

    # 5. Truth table, with null = non-causal and > null_window from every causal SNP
    is_null = np.ones(len(bim), dtype=bool)
    for i in causal_idx:
        near = (bim["CHR"].to_numpy() == bim["CHR"].iloc[i]) & (np.abs(bim["POS"].to_numpy() - bim["POS"].iloc[i]) <= a.null_window)
        is_null &= ~near
    truth = pd.DataFrame({
        "ID": bim["ID"], "CHR": bim["CHR"], "POS": bim["POS"],
        "causal": (beta != 0).astype(int), "null": is_null.astype(int), "beta": np.round(beta, 6),
        **{f"freq_{sp}": np.round(freqs[sp], 4) for sp in SUPERPOPS}, "fst": np.round(fst, 5),
    })
    truth.to_csv(out / "truth_snps.tsv", sep="\t", index=False)

    params = {k: v for k, v in vars(a).items() if k not in ("raw", "out")}
    params |= {"source": "1000 Genomes Phase 3 (release 20130502), GRCh37",
               "n_samples": int(len(fam)), "n_snps": int(len(bim)), "n_null": int(is_null.sum()),
               "samples_per_superpop": samples["population"].value_counts().sort_index().to_dict(),
               "allele_counted": "A1 (bim column 5)"}
    (out / "simulation.json").write_text(json.dumps(params, indent=2) + "\n")
    (out / "inputs.sha256").write_text("".join(f"{sha256(p)}  {p.name}\n" for p in [panel_path, *vcfs]))
    shutil.rmtree(tmp)
    print(json.dumps({k: params[k] for k in ("n_samples", "n_snps", "n_null", "samples_per_superpop")}, indent=2))


if __name__ == "__main__":
    main()
