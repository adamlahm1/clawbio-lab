# Ancestry-aware, rerunnable GWAS

**ClawBio hackathon · Track 3: Omics in under-represented populations**
**Challenge:** produce an association report another team can rerun and get the same numbers.

Next steps: see [`README.md`](README.md#whats-next).

## 1. Brief

**Problem.** In a GWAS that pools people of different ancestries, DNA variants that happen to be more common in one ancestry look linked to any trait that also differs between ancestries, whatever the cause. These are false alarms, and mixed-ancestry and under-represented groups are most exposed to them. The standard fix is to compute each person's ancestry from their DNA (principal components, PCs) and adjust for it. ClawBio's GWAS pipeline doesn't do this, and its PCA skill doesn't connect to it.

**What this project adds.**
- An ancestry-PC step for ClawBio's GWAS pipeline:
  - QC without a pooled Hardy–Weinberg filter.
  - LD pruning.
  - Removal of relatives with ancestry-adjusted kinship, so shared ancestry isn't mistaken for family.
  - PCA on unrelated samples, with relatives projected onto the same axes.
- A comparison of the GWAS with and without the PCs, on data where the truth is known: a simulated cohort, and real 1000 Genomes genotypes with a simulated trait.
- A one-command rerun that reproduces every number exactly, on our machine and on GitHub's machine (CI).
- A **ClawBio skill, `ancestry-gwas`** (`skills/ancestry-gwas/`, MIT). Its `SKILL.md` gives the methods with the reasoning behind each step, how to interpret the results, and the default practices it challenges.

**Result.**

| False genome-wide hits | Simulated cohort | Real 1000 Genomes genotypes |
|---|---|---|
| Linear regression, no PCs | 5,618 (λ 18.5) | 659,746 (λ 56.6) |
| ClawBio `gwas-pipe` as shipped | **11** (λ 1.33) | **3,368** (λ 2.19) |
| ClawBio `gwas-pipe` + ancestry PCs | **0** (λ 1.01) | **0** (λ 0.95) |

On real data the standard relatedness check (KING) also misfired: it flagged **748 of 2,504 people (30%)** as relatives. The ancestry-adjusted method finds 15 related pairs and removes 14 people. **That matches published results:** Gazal et al. 2015 (*Sci Rep* 5:17453, [doi:10.1038/srep17453](https://doi.org/10.1038/srep17453)) report 15 close relationships, including one trio, among the same 2,504 people, and remove 14. They used a different method. We also find one trio.

**Bonus.** I found and patched three ClawBio `gwas-pipe` problems:
- It crashed on any PLINK BED input.
- It ran out of memory at cohort scale.
- It stopped any step that ran longer than 10 minutes.

Details and a plain-language explanation: [`ancestry_pcs/README.md`](ancestry_pcs/README.md).

## 2. Example data

**No patient data is used.** There are two datasets.

**Synthetic (the main example data).** It's in [`ancestry_pcs/example_data/`](ancestry_pcs/example_data/), produced by `ancestry_pcs/simulate.py` (seed 20261205; every parameter is in `simulation.json`).

| File | Contents |
|---|---|
| `cohort.bed/.bim/.fam` | Genotypes: 1,580 simulated people × 20,000 SNPs on 10 chromosomes (PLINK 1 format) |
| `pheno.txt` | Quantitative trait `Y` (REGENIE/PLINK format) |
| `truth_samples.tsv` | Each person's population (POP_A 736, POP_B 252, POP_C 262, ADMIXED 330), ancestry proportions and sibling pair |
| `truth_snps.tsv` | Each SNP's true effect (50 causal), per-population frequency and Fst |
| `simulation.json` | Every simulation parameter |
| `checksums.sha256` | SHA-256 of each data file |

The design: three populations diverged at Fst 0.05/0.10/0.15, an admixed group and 40 sibling pairs. The trait has 25% of its variance from causal SNPs and 15% from a non-genetic effect that depends only on ancestry (the confounder).

**Public: 1000 Genomes Phase 3** (open access, consented for public release):
- **What it is:** 2,504 people from 26 populations, chromosomes 15–22, and 2.29 million SNPs.
- **How you get it:** it isn't stored in the repository. `ancestry_pcs/run_1000g.sh` downloads it from the EBI FTP site and checks every file against `ancestry_pcs/inputs_1000g.sha256`.
- **The trait:** simulated on top of the real genotypes with `prepare_1000g.py`, so the truth is still known: 100 causal SNPs and a non-genetic shift by super-population.

## 3. ClawBio skill to start from

**`gwas-pipe`** (`clawbio/skills/gwas-pipeline/gwas_pipeline.py`, ClawBio 0.7.1). It's the PLINK2 QC + REGENIE association pipeline. This project:
- feeds it a covariate file of ancestry PCs through its existing `--covar` option;
- patches it so it accepts BED input (`patches/01-…`), and so its REGENIE block size (`02-…`) and command timeout (`03-…`) can be set for cohort-scale data. Defaults are unchanged;
- leaves the rest of the pipeline unchanged.

**The skill we built from it: `ancestry-gwas`** (`skills/ancestry-gwas/`):
- It wraps `ancestry_pcs.py` and `gwas-pipe` into one command with `--demo`.
- Each run writes a plain-language report, a `result.json`, figures and a reproducibility bundle (`clawbio.common.reproducibility`).
- It follows ClawBio's skill template, and its conformance self-audit passes.
- It has 10 tests.
- Once ClawBio registers it, it runs as `clawbio run ancestry-gwas`.

Supporting skill: `claw-ancestry-pca`. Its documentation describes the reference-panel PCA this project is working towards, but its code doesn't implement it yet.

## 4. Definition of done

The project is done when every criterion below passes. Criteria 1–8 are checked by one command (criteria 9–10 by the skill tests, see below):

```bash
./setup.sh                    # once
ancestry_pcs/check_done.sh    # runs the analysis twice, then checks every criterion
```

| # | Criterion | How it is checked | Status |
|---|---|---|---|
| 1 | Example data is synthetic, documented and intact | Checksums match; generated by `simulate.py` with a recorded seed | ✅ |
| 2 | Ancestry PCs are computed correctly | (a) Exactly one of each sibling pair removed before PCA. (b) Every sample gets PCs; projection reproduces the fitted PCs (abs. r ≥ 0.999). (c) No pooled HWE filter before PCA | ✅ |
| 3 | ClawBio `gwas-pipe` runs on PLINK BED input | ≥ 99% of variants tested and reported | ✅ |
| 4 | With PCs, the GWAS is not confounded | λGC on non-causal variants between 0.95 and 1.05; zero non-causal variants below the Bonferroni threshold; abs. Spearman ρ(χ², Fst) < 0.05 | ✅ |
| 5 | The report shows the problem without PCs | ClawBio `gwas-pipe` without PCs has ≥ 1 false genome-wide hit | ✅ |
| 6 | Another team gets the same numbers | Fresh clone → `setup.sh` → two runs identical to each other and to the committed `results/ancestry_pcs/checksums.sha256` | ✅ |
| 7 | Write-up for both experts and non-experts | `ancestry_pcs/README.md` has plain-language and technical sections | ✅ |
| 8 | The result holds on real, open data | 1000 Genomes run: with PCs, λGC 0.95–1.05 and zero false genome-wide hits; relatedness removes < 5% of people; a second full run reproduces `results/ancestry_pcs_1000g/checksums.sha256` | ✅ |
| 9 | The ClawBio skill works and reproduces the results | `skills/ancestry-gwas` tests (10). The demo's GWAS tables, PCs and relatives list are byte-identical to `results/ancestry_pcs/`. CI runs the definition of done and the tests on every pull request, on GitHub's machine | ✅ |
| 10 | It matches published results | On 1000 Genomes: 15 related pairs, 14 people removed and 1 trio, as in Gazal et al. 2015. Script: `skills/ancestry-gwas/validation/` | ✅ (totals; pair-by-pair comparison not done yet) |

Criteria 1–7 use the simulation and run in about a minute. Criterion 8 needs the 1000 Genomes download and about 40 minutes per run. `check_done.py` checks its numbers whenever `results/ancestry_pcs_1000g/` exists. Its reproducibility part is the `diff` in `ancestry_pcs/README.md`. Criteria 9–10 are checked by the skill's tests (`pytest skills/ancestry-gwas/tests`), which CI runs together with `check_done.sh`.

**Out of scope for this version** (next steps, not required for done):
- A cohort with real trait measurements, and the whole genome.
- PCs projected onto a global reference panel.
- Choosing the number of PCs from the data instead of fixing it at 10. A collaborator's sweep (`ancestry_pcs/pc_sweep.py`) shows 2 PCs suffice on the simulation and 4 on 1000 Genomes.
