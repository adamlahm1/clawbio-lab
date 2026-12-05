# Ancestry PCs as GWAS covariates

ClawBio hackathon, Track 3 (Omics in under-represented populations), challenge: *produce an association report another team can rerun and get the same numbers.*

ClawBio's `gwas-pipe` never computes ancestry principal components, and `claw-ancestry-pca` doesn't feed anything downstream. This folder adds the missing step and measures, against a known truth, what happens to a GWAS in a mixed-ancestry cohort with and without it.

## In plain terms

### The idea
A GWAS scans thousands of DNA positions to find which ones are linked to a trait, like height or disease risk.

Mixing people from different ancestries causes a trap. Some DNA positions are simply more common in one ancestry than another. If the trait also differs between those groups, for any reason such as diet, environment or healthcare access, those positions look linked to the trait even though they do nothing. They are **false alarms**.

**An analogy:** imagine studying what makes people tall, using a mix of people from two countries. One country happens to be taller on average and also happens to drink more tea. Your study would "discover" that tea makes you tall. The real explanation is which country people come from, not tea.

### The fix
The standard fix is to first work out each person's ancestry from their DNA, using a technique called **PCA**. You then tell the analysis to account for it, which is like saying "compare people within the same background". ClawBio's GWAS tool doesn't do this step. That's the gap this project fills.

### What I did
1. **Created a test group of 1,580 made-up people** from three ancestries, plus mixed-ancestry people and some siblings. Because I made them up, I know which 50 DNA positions truly affect the trait, so I can tell real discoveries from false alarms.
2. **Worked out everyone's ancestry from their DNA** carefully. For example, I set siblings aside so close family doesn't distort the picture.
3. **Ran the GWAS with and without the ancestry correction** and counted the false alarms.

### What I found

| | False alarms |
|---|---|
| Basic analysis, no correction | 5,618 |
| ClawBio's tool as it comes | 11 |
| ClawBio's tool + my ancestry correction | **0** |

ClawBio's tool is already fairly good, but it still raises 11 false alarms. Adding the ancestry step brings that to zero. This matters most for mixed-ancestry and under-represented groups, who are most exposed to the problem.

### Why others can trust it
Anyone can download the project, run one command, and get **exactly the same numbers**, down to the last digit. I tested this from scratch. That is the goal of Track 3's challenge.

### A bonus
I found and fixed a bug in ClawBio. Its GWAS tool crashed on the most common type of genetic data file, the PLINK format, but the bug was hidden because the built-in demo uses a different format.

### What's next
- Try it on **real** human DNA data, not just the simulated group.
- Compare people against a **worldwide reference** of ancestries, not only against each other.

The rest of this page gives the technical detail.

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
3. **Relatedness:** ancestry-adjusted kinship in the style of PC-Relate (Conomos et al. 2016), with a second-degree cutoff of 0.0884. Each person's expected allele frequencies are predicted from their ancestry PCs, so shared ancestry isn't mistaken for family. It found exactly the 40 sibling pairs and removed one of each; median kinship between unrelated people was −0.0003. PLINK2's KING-robust is still available (`--kinship king`), but it fails on real multi-ancestry data (see the 1000 Genomes section).
4. **PCA on the unrelated samples** (10 PCs, with allele weights).
5. **Projection of every sample, relatives included,** onto those weights, so all samples get PCs on one scale. For the unrelated samples the projection reproduces the fitted PCs with |r| = 1.000.

PC1 and PC2 carry 92% of the top-10 variance, and PCs 3–10 are flat. That is what three source populations should give: two axes of ancestry.

## Results

GWAS of the trait four ways, scored on the 19,999 variants tested in every run (Bonferroni threshold 2.5e-6):

| Run | λGC (non-causal) | False positives, Bonferroni | False positives, P < 1e-5 | Causal found (of 50) | ρ(χ², Fst), non-causal |
|---|---|---|---|---|---|
| PLINK2 linear, no PCs | **18.54** | **5,618** | 6,211 | 17 | 0.67 |
| PLINK2 linear + PC1–10 | 1.04 | 0 | 0 | 4 | 0.00 |
| ClawBio gwas-pipe (REGENIE), no PCs | 1.33 | **11** | 21 | 6 | 0.12 |
| ClawBio gwas-pipe (REGENIE) + PC1–10 | 1.01 | 0 | 1 | 3 | 0.00 |

- **Without any correction the GWAS is meaningless.** More than a quarter of all non-causal variants are "genome-wide significant", because they differ in frequency between ancestries and ancestry affects the trait. The 17 causal "hits" are found only because almost everything is significant.
- **REGENIE's whole-genome model absorbs most of the confounding, but not all.** ClawBio's pipeline, as shipped, still reports 11 false genome-wide hits at high-Fst variants, and λ is 1.33.
- **Adding the ancestry PCs removes it.** λ goes to 1.01, there are no false positives, and the association statistic no longer tracks Fst.
- **Power is low (3–6 of 50 causal variants)** because 50 variants share 25% heritability across 1,580 people. That is expected for this design, and it's the same with and without PCs.

Figures: `results/ancestry_pcs/pcs/pca.png`, `compare/qq.png`, `compare/chisq_vs_fst.png`.

## Bug found and fixed in ClawBio 0.7.1

**`gwas-pipe` crashes on any user-supplied PLINK BED input.** `parse_regenie_output()` reads REGENIE columns by fixed position, which assumes the INFO column that REGENIE only writes for BGEN/PGEN input. With BED input every row is misread and skipped, and the Manhattan plot then fails with `ValueError: min() iterable argument is empty`. The bundled demo uses BGEN, which hides the problem.

`patches/01-gwas-pipe-parse-regenie-by-header.patch` makes the parser locate columns by header name. `setup.sh` applies it. With the patch the demo's results are byte-identical to before, and BED input works.

**Also noted, not changed:** REGENIE step 2 is given the raw genotype file, not the QC-filtered one. Variants removed by QC are still tested and reported.

## Limits and next steps

- **Simulated data:** no LD, no assortative mating, and fixed effect sizes across ancestries. The next step is real data (1000 Genomes, or a cohort with under-represented groups), which needs the 1000 Genomes FTP host allowed in the environment.
- **PCs are computed within the cohort.** Projecting onto a reference panel (1000 Genomes or SGDP, as `claw-ancestry-pca` describes but does not do) would give PCs comparable across studies.
- **The number of PCs is fixed at 10.** Choosing it from the data (e.g. Tracy-Widom or the scree) would be more principled; here two PCs carry the signal.
