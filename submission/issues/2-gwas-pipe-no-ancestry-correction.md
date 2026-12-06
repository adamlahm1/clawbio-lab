**Title:** `gwas-pipe` in mixed-ancestry cohorts: no ancestry PCs, and the pooled HWE filter removes ancestry-informative variants

---

### Summary

`gwas-pipe` (ClawBio 0.7.1) has two related problems in multi-ancestry or admixed cohorts, which are exactly the under-represented populations most exposed to confounding:

1. **It never computes ancestry principal components.** `--covar` accepts any covariates, but nothing produces ancestry PCs. The demo's `V1–V3` covariates are simulated, and `claw-ancestry-pca` doesn't feed into `gwas-pipe`. REGENIE's whole-genome model absorbs some population structure, but not all of it.
2. **The default `--hwe 1e-6` filter runs on the pooled cohort.** Pooling populations produces a heterozygote deficit (the Wahlund effect), so the filter removes variants *because* they differ between ancestries.

### Evidence

We used data with a known truth: a trait with a non-genetic shift by ancestry, plus known causal SNPs. Variants within 1 Mb of a causal SNP are excluded from the false-positive count.

| | Synthetic (1,580 people, 3 populations + admixed) | 1000 Genomes Phase 3 genotypes (2,504 people, chr15–22, 2.3 M SNPs) |
|---|---|---|
| `gwas-pipe` as shipped: false genome-wide hits (λGC) | 11 (1.33) | **3,368 (2.19)** |
| `gwas-pipe` + 10 ancestry PCs via `--covar` | 0 (1.01) | 0 (0.95) |
| Variants a pooled `--hwe 1e-6` would remove | 1,240 (6.5%) | **468,576 (36%)** |

Full method, results and a one-command rerun: https://github.com/adamlahm1/clawbio-lab (`ancestry_pcs/`)

### Suggested changes

- Add an option (e.g. `--ancestry-pcs N`) that computes PCs before step 1:
  - LD-prune;
  - remove relatives with an **ancestry-adjusted** kinship estimator;
  - run PCA on unrelated samples and project everyone;
  - append the PCs to `--covar`.

  We have a working implementation (`ancestry_pcs/ancestry_pcs.py`) and are happy to contribute it as a skill or a `gwas-pipe` option.
- Use **KING-robust with care**. On 1000 Genomes with the standard 0.0884 cutoff, it flagged 748 of 2,504 people (30%) as relatives. KING-robust is designed to tolerate population structure, but it is biased upwards in admixed samples and with variants chosen across continents (within CEU, CHB and YRI, median kinship between unrelated people came out at 0.07–0.08). A PC-Relate-style estimator (Conomos et al. 2016) finds 15 pairs and removes 14 people, the same totals Gazal et al. 2015 (Sci Rep 5:17453) report for this release.
- **Skip the pooled HWE filter, or run it per population**, when the cohort is multi-ancestry. At minimum, warn when more than ~1% of variants fail it.
- Optionally, warn when λGC is above 1.1.

Also noticed: REGENIE step 2 is given the raw genotypes rather than the QC-filtered set, so variants removed by QC are still tested and reported.

Found during the ClawBio hackathon (Track 3).
