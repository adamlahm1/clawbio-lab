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
4. **Repeated it on real DNA** from the 1000 Genomes Project: 2,504 real people from 26 populations on five continents, including African-American, Afro-Caribbean, Mexican, Puerto Rican, Colombian and Peruvian groups. Real DNA has no trait measurements, so I added a made-up trait on top, again with a known answer.

### What I found

| False alarms | Made-up people | Real 1000 Genomes DNA |
|---|---|---|
| Basic analysis, no correction | 5,618 | 659,746 |
| ClawBio's tool as it comes | 11 | **3,368** |
| ClawBio's tool + my ancestry correction | **0** | **0** |

ClawBio's tool handles some of the problem itself, but on real, diverse DNA it still raises 3,368 false alarms. Adding the ancestry step brings that to zero. This matters most for mixed-ancestry and under-represented groups, who are most exposed to the problem.

Real DNA also exposed a second problem. The standard way of spotting relatives assumes everyone comes from one population. On the real, mixed data it labelled **748 of 2,504 people (30%) as relatives**, which would have thrown them out of the ancestry step. I replaced it with a method that first accounts for ancestry: it finds the 15 genuinely related pairs and removes only 14 people.

### Why others can trust it
Anyone can download the project, run one command, and get **exactly the same numbers**, down to the last digit. That is the goal of Track 3's challenge. I tested it in three ways:
- **From scratch on my machine.**
- **On GitHub's machine:** GitHub rebuilds everything there for every change and gets identical numbers.
- **Against published science:** the relatives it finds in the real DNA match the number reported in a 2015 scientific paper, which used a different method.

### Bonus fixes
I found and fixed three problems in ClawBio's GWAS tool:
- It crashed on the most common type of genetic data file, the PLINK format. The bug was hidden because the built-in demo uses a different format.
- On real-sized data it ran out of memory.
- It stopped any step that ran longer than 10 minutes.

### Use it as a ClawBio skill
Everything here is packaged as the open-source ClawBio skill [`ancestry-gwas`](../skills/ancestry-gwas/SKILL.md). One command runs it and writes a report that explains its results.

### What's next
- Run on a **full genome** and on a **cohort with real trait measurements**, not just a made-up trait.
- Compare people against a **worldwide reference** of ancestries, not only against each other.

The rest of this page gives the technical detail.

## Rerun it

```bash
./setup.sh                              # once: environments, pinned versions, ClawBio patch
ancestry_pcs/run_all.sh                 # ~15 s; writes results/ancestry_pcs/
ancestry_pcs/check_reproducible.sh      # runs it twice; both must match the committed checksums
```

A fresh copy of the repository, built with `setup.sh`, reproduced all 14 numeric outputs in `results/ancestry_pcs/checksums.sha256` byte for byte. So does GitHub's machine: CI (`.github/workflows/check.yml`) rebuilds the environment from scratch and runs `check_done.sh` for every pull request ([first run](https://github.com/adamlahm1/clawbio-lab/actions/runs/47524438537)).

Real data (about 3 GB download, about 40 minutes on 4 cores, needs `ftp.1000genomes.ebi.ac.uk`):

```bash
ancestry_pcs/run_1000g.sh               # downloads and checksum-verifies the inputs, writes results/ancestry_pcs_1000g/
diff results/ancestry_pcs_1000g/checksums.sha256 <your output>/checksums.sha256
```

A second, independent full run reproduced all 14 checksummed real-data outputs byte for byte, including the 1.4 GB genotype file, the PCs and all four GWAS result tables.

## Data: a simulated cohort with known truth

A simulation makes the answer fully checkable. `simulate.py` generates:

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

## Real data: 1000 Genomes

**Data:**
- **Genotypes:** 1000 Genomes Phase 3 (release 20130502, GRCh37), chromosomes 15–22. That's 2,504 people from 26 populations in five super-populations (AFR 661, AMR 347, EAS 504, EUR 503, SAS 489), and 2,294,799 biallelic SNPs with MAF ≥ 1%.
- **Integrity:** the downloads are checksum-verified against `ancestry_pcs/inputs_1000g.sha256`.

**Trait:** 1000 Genomes has no trait measurements, so `prepare_1000g.py` simulates one on the real genotypes. It has three parts:
- 100 causal SNPs with MAF ≥ 5% (25% of the variance)
- a non-genetic shift by super-population (15%): AFR +1, AMR +0.5, EUR 0, SAS −0.5, EAS −1
- noise

Real genotypes carry linkage disequilibrium, so variants near a causal SNP are genuinely associated. Only variants more than 1 Mb from every causal SNP are counted as null (1,515,992 variants).

### Relatedness on real data: KING fails, ancestry-adjusted kinship works

The pipeline originally used PLINK2's KING-robust kinship with the standard 0.0884 cutoff. It flagged **748 of 2,504 people (30%)** as relatives, 11–53% of every population. KING-robust is designed to tolerate population structure, but it is biased upwards in admixed samples (Conomos et al. 2016). On a variant set chosen across all continents, it overestimates kinship even within a single population:
- Within CEU, CHB and YRI, median kinship between unrelated people was 0.07–0.08 instead of about 0.
- With variants chosen within CEU alone, the median fell to 0.03 and nobody crossed the cutoff.

The default is now an ancestry-adjusted, PC-Relate-style estimator, which measures kinship against each person's ancestry-predicted allele frequencies. On 1000 Genomes:
- Median kinship between unrelated people is −0.0002.
- It finds 15 related pairs: 12 first-degree and 3 second-degree.
- The pairs fall in the populations known to contain cryptic relatives: ASW (6 pairs), GIH (3), STU (2), LWK (2), ACB (1), and one STU–ITU pair.
- Only 14 people are removed before PCA.

**This matches published results.** Gazal et al. 2015 (*Sci Rep* 5:17453, [doi:10.1038/srep17453](https://doi.org/10.1038/srep17453)) analysed the same 2,504 people with a different method, multi-point RELPAIR run within each population. They report 15 unreported relationships closer than first cousins, including one trio, and exclude 14 individuals.

We find:
- 15 pairs;
- 14 people removed;
- one trio (NA20882, NA20891, NA20900; GIH).

One of our pairs crosses two populations (ITU/STU), so the lists can't be identical pair for pair. The 1000 Genomes pedigree file lists only one of these pairs, as third-degree relatives, although the genotypes say first-degree. The rest are undocumented ("cryptic") relatives, as Gazal et al. also found. Details and a rerunnable script: [`skills/ancestry-gwas/validation/`](../skills/ancestry-gwas/validation/validation_1000g_relatives.md).

The list is in `results/ancestry_pcs_1000g/pcs/related_pairs.tsv`.

A pooled HWE filter at 1e-6 would remove **468,576 of 1,310,109 variants (36%)**, almost all for a heterozygote deficit, which is the signature of pooling populations.

### Results

Scored on all 2,294,799 variants (Bonferroni threshold 2.18e-8):

| Run | λGC (null) | False positives, Bonferroni | False positives, P < 1e-5 | Causal found (of 100) | ρ(χ², Fst), null |
|---|---|---|---|---|---|
| PLINK2 linear, no PCs | **56.63** | **659,746** | 869,296 | 48 | 0.72 |
| PLINK2 linear + PC1–10 | 0.99 | 0 | 2 | 5 | 0.00 |
| ClawBio gwas-pipe (REGENIE), no PCs | **2.19** | **3,368** | 23,479 | 7 | 0.23 |
| ClawBio gwas-pipe (REGENIE) + PC1–10 | 0.95 | 0 | 2 | 3 | −0.01 |

- **Real continental structure is far stronger than the simulation's.** Without PCs, ClawBio's pipeline reports 3,368 false genome-wide hits on real data (11 in simulation).
- **With ancestry PCs, there are no false positives in either model.** The association statistic no longer tracks Fst.
- **With PCs, REGENIE is slightly deflated (λ 0.95).** That is conservative, and it's worth checking with more chromosomes or fewer PCs.
- **Power is low (3–7 of 100 causal SNPs)**, as expected for 2,504 people with 100 causal variants sharing 25% heritability.

The REGENIE runs use `--step1-bsize 1000` and `--cmd-timeout 3600`. Both are needed at this scale (see below), and both runs use the same settings.

Figures: `results/ancestry_pcs_1000g/pcs/pca.png`, `compare/qq.png`, `compare/chisq_vs_fst.png`.

## Bugs found and fixed in ClawBio 0.7.1

`setup.sh` applies all three patches in order. With them, the demo's results are byte-identical to before, and the default behaviour is unchanged apart from the BED-input fix.

1. **`gwas-pipe` crashes on any user-supplied PLINK BED input.** `parse_regenie_output()` reads REGENIE columns by fixed position, which assumes the INFO column that REGENIE only writes for BGEN/PGEN input. With BED input every row is misread and skipped, and the Manhattan plot then fails with `ValueError: min() iterable argument is empty`. The bundled demo uses BGEN, which hides the problem. `patches/01-gwas-pipe-parse-regenie-by-header.patch` locates columns by header name.
2. **`gwas-pipe` runs out of memory at cohort scale.** REGENIE step 1 uses a fixed block size of 100. On 1000 Genomes (815,723 step-1 variants) that makes 8,161 blocks, and level 1 needs a matrix about 40,800 on a side (about 13 GB); the run was killed on a 15 GB machine. `patches/02-gwas-pipe-expose-block-sizes.patch` adds `--step1-bsize` and `--step2-bsize` (defaults unchanged). REGENIE recommends 1000.
3. **`gwas-pipe` kills every command after 600 seconds.** REGENIE step 1 on 1000 Genomes needs about 12 minutes on 4 cores. `patches/03-gwas-pipe-configurable-timeout.patch` adds `--cmd-timeout` (default 600; 0 means no limit).

**Also noted, not changed:** REGENIE step 2 is given the raw genotype file, not the QC-filtered one. Variants removed by QC are still tested and reported.

## Limits and next steps

- **The real-data trait is simulated.** The genotypes are real, but the trait is made up so the truth is known. Effect sizes are the same in every ancestry. The next step is a cohort with real trait measurements and under-represented groups.
- **Only chromosomes 15–22 of 1000 Genomes.** A whole-genome run would give REGENIE's step 1 a fuller polygenic model and may change the slight deflation seen with PCs.
- **PCs are computed within the cohort.** Projecting onto a reference panel (1000 Genomes or SGDP, as `claw-ancestry-pca` describes but does not do) would give PCs comparable across studies.
- **Reproducibility is verified on two machines** (ours and GitHub's), both Linux x86_64 with the same pinned binaries. Very different CPUs or maths libraries could differ in the last digits; a numeric-tolerance check would cover that.
- **The number of PCs is fixed at 10.** Choosing it from the data (e.g. Tracy-Widom or the scree) would be more principled; in the simulation two PCs carry the signal; in 1000 Genomes about four do.

## Collaborator — Independent validation

- Independent 1000 Genomes rerun on WSL2: 14 of 14 output files are SHA-256 identical to the committed reference.
- Synthetic PC sweep: two PCs achieve lambda_GC = 1.0343 with zero Bonferroni false positives.
- 1000 Genomes PC sweep: four PCs are sufficient among the tested configurations (0, 2, 4, 6, 10), achieving lambda_GC = 0.9970 with zero Bonferroni false positives.
- Reproducibility evidence and sweep results are available in `results/p3_validation/`.
- These findings are specific to the tested datasets and simulated phenotypes.
