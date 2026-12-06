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

### Why 10 ancestry "directions"?
PCA boils each person's DNA down to a few numbers, each describing one direction of ancestry; an example is "how much African versus non-African ancestry". The data shows how many directions really matter:
- **Made-up people:** 2. They come from three groups, and three groups need two directions to tell them apart.
- **Real 1000 Genomes DNA:** 4. It covers five continental groups.

We still adjust for 10 directions. Too few would leave false alarms behind; too many costs very little. We also fixed the number in advance, so it could not be tuned to make the results look good.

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
- **Power is low (3–6 of 50 causal variants)** because 50 variants share 25% heritability across 1,580 people. That is expected for this design.

### How to read these results

| Column | What it measures | What good looks like |
|---|---|---|
| **λGC** (genomic inflation) | The median association χ² over variants with no true effect, divided by its expected value (0.455). Inflated statistics push it above 1 | **≈ 1.00**. Above about 1.05, something other than the trait's biology, here ancestry, is inflating every test |
| **False positives, Bonferroni** | Variants with no true effect that pass the genome-wide threshold (0.05 / number of tests) | **0**. Each one is a "discovery" someone could waste a follow-up study on |
| **False positives, P < 1e-5** | The same at a looser, "suggestive" threshold | About what chance predicts: roughly 0.2 among 19,999 tests here |
| **Causal found** | True causal variants that pass Bonferroni | As high as possible, *but only counts if false positives are 0*: a test that calls everything significant also "finds" every causal variant |
| **ρ(χ², Fst)** | Rank correlation between a variant's association strength and how much its frequency differs between populations | **≈ 0**. A positive ρ means ancestry-differentiated variants look associated *because* they are differentiated: the signature of confounding |

**Why fewer causal variants are found with PCs (6 → 3 in REGENIE)?**
- **Without PCs, the causal count is inflated with the rest.** The six come alongside 11 false positives, and nothing tells you which are which.
- **Some of the signal is lost when ancestry is adjusted for.** Some causal variants also differ in frequency between populations, so part of their genuine signal points in the same direction as ancestry and is removed with it.

That trade-off is unavoidable in a confounded cohort. A slightly smaller set of hits you can trust beats a larger set you can't.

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
- **With PCs, REGENIE is slightly deflated (λ 0.95).** That is conservative. Chance alone would put about 15 of the 1.5 million null variants below P < 1e-5; we see 2. Possible causes: REGENIE's step-1 model plus 10 PCs on only 8 chromosomes, or more PCs than needed (see "Choosing the number of PCs"). Plain linear regression with the same PCs gives λ 0.99.
- **Power is low (3–7 of 100 causal SNPs)**, as expected for 2,504 people with 100 causal variants sharing 25% heritability.

The REGENIE runs use `--step1-bsize 1000` and `--cmd-timeout 3600`. Both are needed at this scale (see below), and both runs use the same settings.

Figures: `results/ancestry_pcs_1000g/pcs/pca.png`, `compare/qq.png`, `compare/chisq_vs_fst.png`.

## Choosing the number of PCs

Each PC is one axis of genetic variation across the cohort. Each eigenvalue says how much variation that axis carries. Axes that reflect real population structure stand far above the rest; axes that reflect only random noise form a flat floor. With *K* distinct populations, theory predicts *K − 1* axes above the floor (Patterson, Price & Reich 2006, *PLoS Genet* 2:e190, [doi:10.1371/journal.pgen.0020190](https://doi.org/10.1371/journal.pgen.0020190)).

| PC | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Simulation eigenvalue | **77.1** | **59.5** | 1.58 | 1.58 | 1.58 | 1.57 | 1.57 | 1.56 | 1.56 | 1.56 |
| 1000 Genomes eigenvalue | **122.5** | **78.8** | **26.6** | **19.7** | 5.2 | 4.7 | 3.9 | 3.5 | 3.2 | 2.7 |

- **Simulation: 2 PCs carry the structure.** That is exactly *K − 1* for three source populations. PC1 and PC2 hold 92% of the top-10 variance, and PCs 3–10 are a flat noise floor (1.56–1.58). The admixed people fall between the three clusters, at positions set by their ancestry proportions.
- **1000 Genomes: 4 strong PCs.** That is *K − 1* for five continental groups, followed by a sharp drop (19.7 → 5.2). In `results/ancestry_pcs_1000g/pcs/pca.png`:
  - **PC1** separates African from non-African ancestry. The African-American and Afro-Caribbean samples (ASW, ACB) form a tail towards the non-African groups.
  - **PC2** separates East Asian from European ancestry.
  - **PC3** separates South Asian ancestry from the Admixed American samples, which spread out according to their mix of European, Native American and African ancestry.
  - **PC4** isn't plotted.
- **PCs 5–10 on 1000 Genomes slope gently (5.2 → 2.7) rather than sitting flat.** This is most likely finer structure within continents, for example between populations inside Africa, or between Finland and the rest of Europe. We haven't checked which populations each of these PCs separates. It's weaker, but it's above the noise floor.

**Why we still use 10:**
1. **Fixed in advance, the same for both datasets.** The number of PCs was not chosen by looking at which value gave the best λ or the fewest false hits. Choosing it that way would tune the analysis to its own result.
2. **Too few is worse than too many.** Too few PCs leaves residual confounding, which means false hits. Each extra PC costs one degree of freedom out of 1,580 or 2,504 people. A noise-floor PC is unrelated to the trait, so it removes almost nothing.
3. **It covers finer structure.** Our simulated confounder varies only between continental groups, so 4 PCs would do for this trait. A real trait can also vary *within* continents: diet, environment and recruitment site differ between Nigeria and Kenya, or between Finland and Italy. PCs 5–10 guard against that.
4. **It's a widely used default** in large GWAS, so results are comparable with other studies.

**When 10 could be too many:**
- With very few people (hundreds), each PC costs relatively more.
- When causal variants are themselves strongly differentiated between populations, PCs remove part of their real signal.
- On dense whole-genome data without LD pruning, a PC can capture one long LD region instead of ancestry. That is why `ancestry_pcs.py` prunes first.

The slight deflation with REGENIE on 1000 Genomes (λ 0.95) may be a sign of this.

**How to choose for your own data:**
1. Look at the scree plot (right panel of `pca.png`) and count the PCs above the floor.
2. Use at least that many, plus a margin for finer structure.
3. Check that λ is about 1 and ρ(χ², Fst) is about 0 with your choice.
4. Report the number you chose and why, decided before looking at the hits.

A sweep of k = 0 to 10 PCs, measuring λ and false and true positives for each, is under way (P3 in `ROADMAP.md`) and will be added here.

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
- **The number of PCs is fixed at 10.** This is deliberate (see "Choosing the number of PCs"). A formal test such as Tracy-Widom (Patterson et al. 2006), together with the k = 0–10 sweep, would let the skill pick a minimum automatically.
