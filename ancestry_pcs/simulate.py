#!/usr/bin/env python3
"""Simulate a genetically structured cohort with a confounded quantitative trait.

Ground truth is written alongside the genotypes, so a GWAS run on these data
can be scored: which variants are truly causal, and how much of the trait is
driven by ancestry rather than genotype.

Model
-----
* Allele frequencies: Balding-Nichols. An ancestral frequency p ~ U(0.05, 0.95)
  per SNP; each source population draws its frequency from
  Beta(p(1-F)/F, (1-p)(1-F)/F), where F is that population's divergence (Fst)
  from the ancestral pool.
* Samples: three source populations plus one admixed group whose ancestry
  proportions over the three sources are drawn per person from a Dirichlet.
* Relatives: sibling pairs. Two parents are drawn from the sample's ancestry,
  and each child inherits one allele per SNP from each parent at random.
* SNPs are simulated independently (no linkage disequilibrium).
* Trait: y = genetic + confounder + noise, each standardised. `genetic` is a
  sum over causal SNPs (heritability h2). `confounder` is a non-genetic effect
  that depends only on ancestry (e.g. environment or diet differing between
  groups), which produces false associations at SNPs whose frequency differs
  between ancestries.

Outputs (in --out directory)
----------------------------
cohort.bed/.bim/.fam   PLINK 1 binary genotypes
pheno.txt              FID IID Y (whitespace separated, REGENIE format)
truth_samples.tsv      per sample: population label, ancestry proportions, sibling pair id
truth_snps.tsv         per SNP: causal flag, effect size, per-population frequencies, Fst
simulation.json        every parameter, including the random seed
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

POPS = ["POP_A", "POP_B", "POP_C"]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, help="Output directory")
    p.add_argument("--seed", type=int, default=20261205)
    p.add_argument("--n-chrom", type=int, default=10)
    p.add_argument("--snps-per-chrom", type=int, default=2000)
    p.add_argument("--fst", type=float, nargs=3, default=[0.05, 0.10, 0.15],
                   help="Divergence of POP_A, POP_B, POP_C from the ancestral pool")
    p.add_argument("--n-pop", type=int, nargs=3, default=[700, 250, 250],
                   help="Unrelated samples per source population")
    p.add_argument("--n-admixed", type=int, default=300)
    p.add_argument("--admix-alpha", type=float, nargs=3, default=[2.0, 1.0, 1.0],
                   help="Dirichlet parameters for admixed ancestry proportions")
    p.add_argument("--n-sib-pairs", type=int, default=40)
    p.add_argument("--n-causal", type=int, default=50)
    p.add_argument("--h2", type=float, default=0.25, help="Variance explained by causal SNPs")
    p.add_argument("--confounder-var", type=float, default=0.15,
                   help="Variance explained by the ancestry-only (non-genetic) effect")
    p.add_argument("--confounder-shift", type=float, nargs=3, default=[0.0, 1.0, -1.0],
                   help="Relative non-genetic shift for each source population")
    p.add_argument("--missing-rate", type=float, default=0.002)
    return p.parse_args()


def genotypes_from_freqs(rng: np.random.Generator, freqs: np.ndarray) -> np.ndarray:
    """freqs: (n_samples, n_snps) individual-specific allele frequencies -> 0/1/2 counts."""
    return (rng.random(freqs.shape) < freqs).astype(np.int8) + (rng.random(freqs.shape) < freqs).astype(np.int8)


def transmit(rng: np.random.Generator, parent: np.ndarray) -> np.ndarray:
    """One allele from a 0/1/2 parent genotype: het parents pass the counted allele with prob 0.5."""
    return np.where(parent == 1, rng.random(parent.shape) < 0.5, parent == 2).astype(np.int8)


def write_bed(path: Path, geno: np.ndarray) -> None:
    """Write a variant-major PLINK .bed. geno: (n_samples, n_snps), counts of the .bim A1 allele, -1 = missing."""
    n, m = geno.shape
    # PLINK 2-bit codes: 00 hom A1, 01 missing, 10 het, 11 hom A2
    code = np.empty_like(geno, dtype=np.uint8)
    code[geno == 2] = 0b00
    code[geno == 1] = 0b10
    code[geno == 0] = 0b11
    code[geno < 0] = 0b01
    pad = (-n) % 4
    codes = np.concatenate([code.T, np.full((m, pad), 0b00, np.uint8)], axis=1).reshape(m, -1, 4)
    packed = codes[:, :, 0] | (codes[:, :, 1] << 2) | (codes[:, :, 2] << 4) | (codes[:, :, 3] << 6)
    with open(path, "wb") as fh:
        fh.write(bytes([0x6C, 0x1B, 0x01]))
        fh.write(packed.astype(np.uint8).tobytes())


def main() -> None:
    a = parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    n_snps = a.n_chrom * a.snps_per_chrom
    p_anc = rng.uniform(0.05, 0.95, n_snps)
    pop_freq = np.empty((3, n_snps))
    for k, F in enumerate(a.fst):
        pop_freq[k] = rng.beta(p_anc * (1 - F) / F, (1 - p_anc) * (1 - F) / F)
    pop_freq = np.clip(pop_freq, 1e-3, 1 - 1e-3)

    # Ancestry proportions (rows sum to 1) and labels for every unrelated founder sample
    q_rows, labels = [], []
    for k, n in enumerate(a.n_pop):
        q = np.zeros((n, 3)); q[:, k] = 1
        q_rows.append(q); labels += [POPS[k]] * n
    q_rows.append(rng.dirichlet(a.admix_alpha, a.n_admixed)); labels += ["ADMIXED"] * a.n_admixed
    Q = np.vstack(q_rows)
    geno = genotypes_from_freqs(rng, Q @ pop_freq)

    # Sibling pairs: two children of the same two parents, parents drawn with the ancestry of a random sample
    sib_q, sib_labels, sib_geno, sib_pair = [], [], [], []
    for pair in range(a.n_sib_pairs):
        src = rng.integers(0, len(Q))
        f = (Q[src] @ pop_freq)[None, :]
        mum, dad = genotypes_from_freqs(rng, f)[0], genotypes_from_freqs(rng, f)[0]
        for _ in range(2):
            sib_geno.append(transmit(rng, mum) + transmit(rng, dad))
            sib_q.append(Q[src]); sib_labels.append(labels[src]); sib_pair.append(f"SIB{pair + 1:03d}")
    geno = np.vstack([geno, np.array(sib_geno)])
    Q = np.vstack([Q, np.array(sib_q)])
    labels += sib_labels
    pair_ids = ["NA"] * (len(labels) - len(sib_pair)) + sib_pair
    n = len(labels)

    # Trait
    causal = np.sort(rng.choice(n_snps, a.n_causal, replace=False))
    beta = np.zeros(n_snps)
    beta[causal] = rng.normal(0, 1, a.n_causal)
    genetic = geno[:, causal].astype(float) @ beta[causal]
    confounder = Q @ np.array(a.confounder_shift)

    def standardise(x: np.ndarray) -> np.ndarray:
        return (x - x.mean()) / x.std()

    noise_var = 1 - a.h2 - a.confounder_var
    y = (np.sqrt(a.h2) * standardise(genetic) + np.sqrt(a.confounder_var) * standardise(confounder)
         + np.sqrt(noise_var) * rng.normal(0, 1, n))

    # Missingness (applied after the trait so it does not change the truth)
    geno_obs = geno.copy()
    geno_obs[rng.random(geno.shape) < a.missing_rate] = -1

    ids = [f"S{i + 1:05d}" for i in range(n)]
    write_bed(out / "cohort.bed", geno_obs)
    chrom = np.repeat(np.arange(1, a.n_chrom + 1), a.snps_per_chrom)
    pos = np.tile(np.arange(1, a.snps_per_chrom + 1) * 50_000, a.n_chrom)
    snp_ids = [f"snp{c}_{p}" for c, p in zip(chrom, pos)]
    with open(out / "cohort.bim", "w") as fh:
        for c, s, p in zip(chrom, snp_ids, pos):
            fh.write(f"{c}\t{s}\t0\t{p}\tA\tG\n")
    with open(out / "cohort.fam", "w") as fh:
        for i in ids:
            fh.write(f"{i}\t{i}\t0\t0\t0\t-9\n")
    with open(out / "pheno.txt", "w") as fh:
        fh.write("FID IID Y\n")
        for i, v in zip(ids, y):
            fh.write(f"{i} {i} {v:.6f}\n")

    with open(out / "truth_samples.tsv", "w") as fh:
        fh.write("IID\tpopulation\tq_POP_A\tq_POP_B\tq_POP_C\tsib_pair\n")
        for i, lab, q, sp in zip(ids, labels, Q, pair_ids):
            fh.write(f"{i}\t{lab}\t{q[0]:.4f}\t{q[1]:.4f}\t{q[2]:.4f}\t{sp}\n")

    # Fst across the three source populations (Hudson-style ratio of averages is overkill here; use Nei's Gst)
    pbar = pop_freq.mean(0)
    fst_snp = pop_freq.var(0) / (pbar * (1 - pbar))
    with open(out / "truth_snps.tsv", "w") as fh:
        fh.write("ID\tCHR\tPOS\tcausal\tbeta\tfreq_POP_A\tfreq_POP_B\tfreq_POP_C\tfst\n")
        for j in range(n_snps):
            fh.write(f"{snp_ids[j]}\t{chrom[j]}\t{pos[j]}\t{int(beta[j] != 0)}\t{beta[j]:.6f}\t"
                     f"{pop_freq[0, j]:.4f}\t{pop_freq[1, j]:.4f}\t{pop_freq[2, j]:.4f}\t{fst_snp[j]:.5f}\n")

    params = vars(a) | {"n_samples": n, "n_snps": n_snps, "allele_counted": "A (bim column 5)"}
    (out / "simulation.json").write_text(json.dumps(params, indent=2) + "\n")
    print(f"Simulated {n} samples x {n_snps} SNPs ({a.n_causal} causal) -> {out}")


if __name__ == "__main__":
    main()
