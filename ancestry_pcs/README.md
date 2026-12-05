# Ancestry PCs as GWAS covariates

ClawBio hackathon, Track 3 (Omics in under-represented populations), challenge: *produce an association report another team can rerun and get the same numbers.*

ClawBio's `gwas-pipe` never computes ancestry principal components, and `claw-ancestry-pca` doesn't feed anything downstream. This folder adds the missing step and measures, against a known truth, what happens to a GWAS in a mixed-ancestry cohort with and without it.

## Rerun it

```bash
./setup.sh                              # once: environments, pinned versions, ClawBio patch
ancestry_pcs/run_all.sh                 # ~15 s; writes results/ancestry_pcs/
ancestry_pcs/check_reproducible.sh      # runs it twice; both must match the committed checksums
```

A fresh copy of the repository, built with `setup.sh`, reproduced all 14 numeric outputs in `results/ancestry_pcs/checksums.sha256` byte for byte.

## Data: a simulated cohort with known truth

Public reference data (1000 Genomes) is not reachable from the environment this was built in, and a simulation makes the answer checkable. `simulate.py` generates:

- **1,580 people:** three source populations (POP_A 736, POP_B 252, POP_C 262) diverged from a common ancestor at Fst 0.05, 0.10 and 0.15. There are also 330 admixed people with mixed ancestry proportions, standing in for an under-represented group, and 40 sibling pairs.
- **20,000 independent SNPs** on 10 chromosomes. There is no linkage disequilibrium, so LD pruning has little to do here.
- **A quantitative trait** with three parts: 50 causal SNPs (25% of the variance), a non-genetic effect that depends only on ancestry (15%, e.g. diet or environment differing between groups), and noise.

Every variant's true effect and Fst, and every person's ancestry, are saved in `truth_*.tsv`.

## Method: `ancestry_pcs.py`

1. **QC:** MAF ≥ 0.05, variant and sample missingness ≤ 2%. There is **no HWE filter**. In a pooled multi-ancestry cohort, HWE tests fail at exactly the variants that differ between ancestries (the Wahlund effect). Here a 1e-6 filter, gwas-pipe's default, would have removed **1,240 variants (6.5%)**.
2. **LD pruning:** `--indep-pairwise 50 5 0.1`.
3. **Relatedness:** KING kinship with `--king-cutoff 0.0884` (second degree). It removed exactly 40 samples, one from each sibling pair and no one else.
4. **PCA on the unrelated samples** (10 PCs, with allele weights).
5. **Projection of every sample, relatives included,** onto those weights, so all samples get PCs on one scale. For the unrelated samples the projection reproduces the fitted PCs with |r| = 1.000.

PC1 and PC2 carry 92% of the top-10 variance, and PCs 3–10 are flat. That is what three source populations should give: two axes of ancestry.

## Results

GWAS of the trait four ways, scored on the 19,999 variants tested in every run (Bonferroni threshold 2.5e-6):

| Run | λGC (non-causal) | False positives, Bonferroni | False positives, P < 1e-5 | Causal found (of 50) | ρ(χ², Fst), non-causal |
|---|---|---|---|---|---|
| PLINK2 linear, no PCs | **18.54** | **5,618** | 6,211 | 17 | 0.67 |
| PLINK2 linear + PC1–10 | 1.03 | 0 | 0 | 4 | 0.00 |
| ClawBio gwas-pipe (REGENIE), no PCs | 1.33 | **11** | 21 | 6 | 0.12 |
| ClawBio gwas-pipe (REGENIE) + PC1–10 | 1.01 | 0 | 1 | 3 | 0.00 |

- **Without any correction the GWAS is meaningless.** More than a quarter of all non-causal variants are "genome-wide significant", because they differ in frequency between ancestries and ancestry affects the trait. The 17 causal "hits" are found only because almost everything is significant.
- **REGENIE's whole-genome model absorbs most of the confounding, but not all.** ClawBio's pipeline, as shipped, still reports 11 false genome-wide hits at high-Fst variants, and λ is 1.33.
- **Adding the ancestry PCs removes it.** λ goes to 1.01, there are no false positives, and the association statistic no longer tracks Fst.
- **Power is low (3–6 of 50 causal variants)** because 50 variants share 25% heritability across 1,580 people. That is expected for this design, and it's the same with and without PCs.

Figures: `results/ancestry_pcs/pcs/pca.png`, `compare/qq.png`, `compare/chisq_vs_fst.png`.

## Bug found and fixed in ClawBio 0.7.1

**`gwas-pipe` crashes on any user-supplied PLINK BED input.** `parse_regenie_output()` reads REGENIE columns by fixed position, which assumes the INFO column that REGENIE only writes for BGEN/PGEN input. With BED input every row is misread and skipped, and the Manhattan plot then fails with `ValueError: min() iterable argument is empty`. The bundled demo uses BGEN, which hides the problem.

`patches/gwas-pipe-parse-regenie-by-header.patch` makes the parser locate columns by header name. `setup.sh` applies it. With the patch the demo's results are byte-identical to before, and BED input works.

**Also noted, not changed:** REGENIE step 2 is given the raw genotype file, not the QC-filtered one. Variants removed by QC are still tested and reported.

## Limits and next steps

- **Simulated data:** no LD, no assortative mating, and fixed effect sizes across ancestries. The next step is real data (1000 Genomes, or a cohort with under-represented groups), which needs the 1000 Genomes FTP host allowed in the environment.
- **PCs are computed within the cohort.** Projecting onto a reference panel (1000 Genomes or SGDP, as `claw-ancestry-pca` describes but does not do) would give PCs comparable across studies.
- **The number of PCs is fixed at 10.** Choosing it from the data (e.g. Tracy-Widom or the scree) would be more principled; here two PCs carry the signal.
