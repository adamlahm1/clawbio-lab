# Ancestry-aware, rerunnable GWAS: demo walkthrough

**ClawBio hackathon · Track 3: Omics in under-represented populations**
*Challenge: produce an association report another team can rerun and get the same numbers.*

> **How to use this page:** scroll top to bottom while you talk. Every figure and terminal output below is real, recorded from this repository, so nothing has to run live. Speaker notes are folded under **🗣 Say**. The timings follow [`DEMO.md`](DEMO.md).

---

## 1 · The problem (0:00–0:30)

When a GWAS pools people of different ancestries, DNA variants that are simply **more common in one ancestry** look linked to **any trait that also differs between ancestries**: diet, environment, healthcare access. These are **false hits**, and mixed-ancestry and under-represented groups are hit hardest.

**Standard fix:** compute each person's ancestry from their DNA (principal components, **PCs**) and adjust for it.
**ClawBio's GWAS pipeline (`gwas-pipe`) doesn't do this.** We added it.

<details><summary>🗣 Say</summary>

"Imagine studying what makes people tall, using people from two countries. One country is taller on average and also drinks more tea. Your study 'discovers' that tea makes you tall. In genetics, the 'tea' is any DNA variant that's more common in one group. ClawBio's GWAS pipeline has no step to correct for that. We added one, and made it rerun to the same numbers anywhere."
</details>

---

## 2 · The data: known truth, no patient data (0:30–0:40)

| | Synthetic cohort | Real 1000 Genomes genotypes |
|---|---|---|
| People | 1,580 made-up people: 3 populations, an admixed group and 40 sibling pairs | **2,504 real people, 26 populations, 5 continents** (open access) |
| Variants | 20,000 SNPs | 2.29 million SNPs (chromosomes 15–22) |
| Trait | Simulated: 50 causal SNPs + a non-genetic shift by ancestry (the confounder) | Simulated on the real DNA: 100 causal SNPs + a shift by continent |
| Why simulate the trait? | **So we know which hits are real and which are false** | Same |

<details><summary>🗣 Say</summary>

"Real DNA from 1000 Genomes includes African-American, Afro-Caribbean, Mexican, Puerto Rican, Colombian and Peruvian samples. Because we simulated the trait on top, we know exactly which DNA positions truly matter, so every false hit can be counted."
</details>

---

## 3 · The ancestry map our step computes (0:40–1:00)

**Real 1000 Genomes data:**

![Ancestry PCs on 1000 Genomes: PC1 vs PC2, PC2 vs PC3, scree plot](../results/ancestry_pcs_1000g/pcs/pca.png)

- **PC1** separates African from non-African ancestry. The **African-American and Afro-Caribbean** samples form the tail between the two.
- **PC2** separates East Asian from European ancestry. **PC3** separates South Asian ancestry from the **Latin American** samples, which spread out according to their mix of ancestries.
- **✕** marks relatives. They are set aside when the axes are fitted, then placed back on them, so nobody is dropped.
- **Scree plot (right):** 4 strong axes (122, 79, 27, 20), then a drop to about 5. That is 5 continental groups minus 1.

<details><summary>Synthetic cohort version</summary>

![Ancestry PCs on the synthetic cohort](../results/ancestry_pcs/pcs/pca.png)

Three populations sit at the corners and the admixed people fill the space between them. The scree plot shows exactly **2** real axes (77, 60), then a flat floor at 1.6.
</details>

<details><summary>🗣 Say</summary>

"Each dot is a person. Mixed ancestry shows up as positions between the clusters. That's exactly the group a pooled analysis gets wrong."
</details>

---

## 4 · The headline (1:00–1:15)

| False genome-wide hits (λGC) | Synthetic | Real 1000 Genomes |
|---|---|---|
| Linear regression, no correction | 5,618 (18.5) | 659,746 (56.6) |
| **ClawBio `gwas-pipe` as shipped** | **11** (1.33) | **3,368** (2.19) |
| **ClawBio `gwas-pipe` + our ancestry PCs** | **0** (1.01) | **0** (0.95) |

**λGC (genomic inflation):** about 1.0 means calibrated. Above 1 means ancestry is inflating every test.

<details><summary>🗣 Say</summary>

"On real, diverse DNA, ClawBio's pipeline as shipped reports 3,368 genome-wide hits that we know are false. Add our ancestry step and it's zero."
</details>

---

## 5 · Before and after, across the genome (1:15–1:30)

![Manhattan plots, 1000 Genomes: before (3,368 false hits) and after (0) adding ancestry PCs](figures/manhattan_1000g.png)

- **Top, as shipped:** whole chromosomes (16, 20, parts of 21–22) rise above the significance line. That isn't biology; it's ancestry.
- **Bottom, with our PCs:** a few narrow peaks remain. Those are where the true causal variants are. Everything else drops below the line.
- Both panels share the same scale. The dashed line is the conventional 5e-8; false hits are counted at the stricter Bonferroni threshold for 2.29 M tests (2.18e-8).

<details><summary>Synthetic cohort version</summary>

![Manhattan plots, synthetic cohort: before (11 false hits) and after (0)](figures/manhattan_synthetic.png)
</details>

<details><summary>🗣 Say / if asked</summary>

"Without correction, entire chromosomes light up. That's the signature of confounding, not of genes. With our PCs, only sharp peaks remain, at the variants we know are causal."

*If asked why some chromosomes are inflated more than others:* "REGENIE fits a separate model for each chromosome it leaves out, and it absorbs population structure unevenly. The PCs fix it everywhere."

*Note:* these Manhattan plots were redrawn from the pipeline's result tables (`make_figures.py`), because ClawBio's built-in Manhattan plot mislabels the chromosome axis.
</details>

---

## 6 · The QQ plot: is the test calibrated? (1:30–1:45)

![QQ plot, 1000 Genomes, non-causal variants only](../results/ancestry_pcs_1000g/compare/qq.png)

The **dashed diagonal** is what you'd see with no false signal. Legend names: `glm` = plain linear regression, `regenie` = ClawBio `gwas-pipe`; `noPC` / `PC` = without / with our ancestry PCs.
- **Red-orange:** no correction at all. Off the chart.
- **Yellow:** ClawBio as shipped. Better, but still well above the line.
- **Green and blue:** with our PCs. On the line.

<details><summary>Synthetic cohort version</summary>

![QQ plot, synthetic cohort](../results/ancestry_pcs/compare/qq.png)
</details>

<details><summary>Optional: why the false hits happen (χ² vs Fst)</summary>

![Association strength vs population differentiation, 1000 Genomes](../results/ancestry_pcs_1000g/compare/chisq_vs_fst.png)

Each grey dot is a variant with no effect. The x-axis shows how much its frequency differs between populations (Fst). **Without PCs** (panels 1 and 3), association strength climbs with Fst: variants look associated *because* they differ between populations. **With PCs** (panels 2 and 4), the link is gone: rank correlation 0.23 → −0.01.
</details>

---

## 7 · Second finding: the standard relatedness check fails on diverse data (1:45–2:15)

Before PCA, close relatives must be set aside. The usual tool, **KING**, compared with our **ancestry-adjusted kinship (PC-Relate-style)**, on 1000 Genomes:

| | KING-robust (standard) | Ancestry-adjusted (ours) |
|---|---|---|
| People flagged as relatives | **748 of 2,504 (30%)** | **14** |
| Median kinship between unrelated people | 0.07–0.08 within CEU, CHB and YRI (should be about 0) | −0.0002 |

**And it matches published science.** Gazal et al. 2015 (*Sci Rep* 5:17453, [doi:10.1038/srep17453](https://doi.org/10.1038/srep17453)) analysed the same 2,504 people with a different method:

| | Published | Ours |
|---|---|---|
| Close relationships (closer than first cousins) | 15 | **15** ✅ |
| People removed | 14 | **14** ✅ |
| Trios | 1 | **1** ✅ (NA20882 + NA20891 + NA20900, GIH) |

*The totals match. Pair for pair they can't be identical: one of our pairs crosses two populations, which their per-population search couldn't find.* Details: [`validation`](../skills/ancestry-gwas/validation/validation_1000g_relatives.md)

<details><summary>🗣 Say</summary>

"Real data broke a standard step. KING called 30% of 1000 Genomes 'relatives'. A naive pipeline would throw out a third of a diverse cohort, mostly from the admixed and South Asian groups. Our ancestry-adjusted method removes 14 people, exactly the number a 2015 *Scientific Reports* study found with a completely different method."
</details>

---

## 8 · Why 10 PCs? (if asked)

| PC | 1 | 2 | 3 | 4 | 5 | 6–10 |
|---|---|---|---|---|---|---|
| Synthetic eigenvalue | **77.1** | **59.5** | 1.58 | 1.58 | 1.58 | 1.56–1.57 (flat floor) |
| 1000 Genomes eigenvalue | **122.5** | **78.8** | **26.6** | **19.7** | 5.2 | 4.7 → 2.7 |

- The data says **2** axes (synthetic, 3 groups) and **4** axes (1000 Genomes, 5 groups): *K − 1*, as predicted by Patterson, Price & Reich 2006 ([doi:10.1371/journal.pgen.0020190](https://doi.org/10.1371/journal.pgen.0020190)).
- **We use 10, fixed in advance.**
  - Too few PCs leave false hits.
  - An extra noise PC costs one degree of freedom out of thousands of people.
  - PCs 5–10 guard against finer differences within continents.
  - Choosing the number after looking at the results would tune the analysis to its own answer.

**P3 tested it directly:** they reran the GWAS adjusting for k = 0 to 10 PCs.

![λGC and false hits against the number of PCs, both datasets](figures/pc_sweep.png)

- **Synthetic:** at k = 2, λ is 1.03 with 0 false hits, and the curve is flat afterwards.
- **1000 Genomes:** at k = 2, λ is still 1.33 with **444 false hits**. At k = 4 it reaches 1.00 with 0, and it stays there at k = 6 and 10.
- **Our fixed 10 PCs** gives λ 0.99 and 0 false hits. The extra PCs cost nothing measurable.
- **The sweep reproduces:** it reran on our machine to identical tables.

<details><summary>🗣 Say</summary>

"Theory says K minus 1 PCs, and our teammate's sweep confirms it: 2 for three populations, 4 for five continents. With only 2 on real data there are still 444 false hits. We adjust for 10, chosen in advance, because missing one causes false hits while an extra one costs nothing measurable."
</details>

---

## 9 · Another team gets the same numbers (2:15–2:45)

**One command rebuilds the pinned environment, runs everything twice, and checks every output against committed checksums.** Recorded on our machine ([full output](recorded/check_done.txt)):

```text
$ ancestry_pcs/check_done.sh
== Criterion 6: reproducibility
PASS: two runs on this machine are identical (14 files)
PASS: matches the committed results/ancestry_pcs/checksums.sha256

== Criteria 1-5, 7
PASS  1 Example data is synthetic and intact                              6 files checksum-verified, generated by simulate.py with seed 20261205
PASS  2a Relatives removed before PCA: exactly one per sibling pair       40 removed, 40 distinct pairs of 40
PASS  2b Every sample gets PCs; projection reproduces the fit             1580/1580 samples; |r| PC1 1.0, PC2 1.0
PASS  2c No pooled HWE filter before PCA                                  a pooled 1e-6 filter would have removed 1240 variants
PASS  3 ClawBio gwas-pipe runs on PLINK BED input                         19999/20000 variants scored
PASS  4 With PCs: no inflation, no false genome-wide hits                 lambda 1.0084, false positives 0.0, rho(chi2,Fst) 0.0041
PASS  5 The report shows the problem without PCs                          without PCs: lambda 1.3295, false positives 11.0
PASS  8 Real 1000 Genomes data: PCs remove confounding; relatedness sane  lambda 0.9525, false positives 0.0, 14/2504 removed as relatives (reproducibility: see README)
PASS  7 Plain-language and technical write-up present                     ancestry_pcs/README.md, PROJECT.md

9/9 criteria passed (criterion 6, reproducibility: check_reproducible.sh)

real	0m50.136s
```

**On a different machine.** GitHub rebuilds everything from scratch for every pull request ([run](https://github.com/adamlahm1/clawbio-lab/actions/runs/47524438537), [excerpt](recorded/ci_run.txt)):

```text
PASS: two runs on this machine are identical (14 files)
PASS: matches the committed results/ancestry_pcs/checksums.sha256
9/9 criteria passed
============================= 10 passed in 14.80s ==============================
```

**Real data, on a third machine:** our teammate P3 cloned the repository on their own Windows laptop (WSL2) and ran `./setup.sh` and the full 1000 Genomes analysis, about 40 minutes. **14 of 14 outputs were byte-identical** to ours, including the 1.4 GB genotype file and all four GWAS tables ([checksums](../results/p3_validation/1000g/checksums.sha256), [versions](../results/p3_validation/1000g/versions.txt)).

| Machine | Data | Identical outputs |
|---|---|---|
| Ours (cloud, Linux) | synthetic + 1000 Genomes, two runs each | 14/14 + 14/14 |
| GitHub (fresh build on every PR) | synthetic | 14/14 |
| **P3's laptop (Windows, WSL2)** | **1000 Genomes** | **14/14** |

<details><summary>🗣 Say</summary>

"This is the challenge itself. Not 'similar' numbers: identical to the last digit on three machines. Ours; GitHub's, which rebuilds everything from scratch every time we change anything; and a teammate's own Windows laptop, which reran the full real-data analysis and matched all 14 files."
</details>

---

## 10 · It's a ClawBio skill: `ancestry-gwas` (optional)

```text
$ python skills/ancestry-gwas/ancestry_gwas.py --demo --output demo
{
  "n_samples": 1580,
  "n_related_pairs": 40,
  "n_variants_failing_pooled_hwe_1e-6": 1240,
  "lambda_gc_without_pcs": 1.334,
  "lambda_gc_with_pcs": 1.011,
  "false_positives_bonferroni_without_pcs": 11,
  "false_positives_bonferroni_with_pcs": 0,
  ...
}
Report: demo/report.md
real	0m15.372s
```

([full output](recorded/skill_demo.txt) · [the report it wrote](recorded/skill_demo/report.md))

![QQ plot from the skill's demo report](recorded/skill_demo/qq.png)

- **[`SKILL.md`](../skills/ancestry-gwas/SKILL.md)** gives the methods with the reasoning behind each step, how to interpret the results, and the practices it challenges.
- **10 tests**, run by GitHub's checks on every change. One of them requires the output to be **byte-identical** to the committed results.
- **Open source (MIT).**

<details><summary>If asked: "6 hits" vs "11 false hits"?</summary>

The summary's "6 variants at P < 5e-8" counts **all** variants at the stricter 5e-8 line. The headline uses the Bonferroni line for 20,000 tests (2.5e-6): 17 variants pass it, of which **6 are true causal and 11 are false**. With PCs: 3 pass, all causal, 0 false.
</details>

---

## 11 · Challenging the culture, sharing the fixes (2:45–3:00)

**Defaults that quietly remove diversity:**

| Common default | What it did on 1000 Genomes | What we do |
|---|---|---|
| Pooled Hardy–Weinberg filter | Would delete **36%** of variants: the ones that differ between ancestries | Skip it before PCA, and report what it would remove |
| KING relatedness | Flags **30%** of people as relatives | Ancestry-adjusted kinship: 14 people, matching the published count |
| "REGENIE handles structure" | **3,368** false hits | Add PCs explicitly and *measure* what's left |

**Fixes shared with ClawBio** (3 patches, applied by `setup.sh`, bug reports in [`issues/`](issues/)):
1. `gwas-pipe` **crashed on any PLINK BED input**. The demo uses another format, so nobody noticed.
2. It **ran out of memory** at cohort scale.
3. It **killed any step longer than 10 minutes**.

<details><summary>🗣 Say</summary>

"These defaults were designed for single-ancestry cohorts. On diverse data they quietly throw away the people and variants that make a cohort diverse. Our skill changes them and shows the effect of each. And everything is open source, with the fixes offered back to ClawBio."
</details>

---

## 12 · Limitations (be upfront)

- **The trait is simulated**, both on the synthetic cohort and on 1000 Genomes. On 1000 Genomes the DNA is real. That is deliberate, so false hits can be counted. A real-trait cohort is next.
- **Only chromosomes 15–22** of 1000 Genomes were used. With PCs, REGENIE is slightly conservative (λ 0.95; plain regression with the same PCs gives 0.99).
- **PCs are computed within the cohort**, not projected onto a global reference panel.
- **Power is modest** (3–7 causal variants found), as expected for this design. The point is that the hits are *trustworthy*.
- **Reproducibility is verified on two Linux x86_64 machines.** Very different hardware could differ in the last digits.

---

## Backup: likely questions

| Question | Answer |
|---|---|
| Isn't REGENIE enough? | It absorbs most of the confounding but not all: 3,368 false hits on real data, λ 2.19. |
| Why fewer causal hits with PCs? | Without PCs, the causal "hits" came mixed in with false ones. With PCs, some genuine signal that lines up with ancestry is removed too. Fewer, trustworthy hits beat more untrustworthy ones. |
| λ 0.95: is that bad? | It's slightly conservative, not dangerous. Chance alone would put about 23 of the 2.29 M null variants below P < 1e-5; we see 2. The cause isn't pinned down yet (plain regression with the same PCs gives 0.99). |
| How do you know it's right? | Three ways. Byte-identical reruns on two machines; 0 false hits against the known truth; and on 1000 Genomes, the published relatives count (Gazal et al. 2015). |
| Why not ClawBio's `claw-ancestry-pca`? | Its docs describe PCA against a reference panel, but its code runs plain PCA with no LD pruning or relatedness filter, and it doesn't feed the GWAS pipeline. |
| Can I use it on my data? | `python skills/ancestry-gwas/ancestry_gwas.py --bfile <prefix> --pheno <file> --trait <col> --output <dir> --compare` |

---

*Figures:*
- [`results/ancestry_pcs_1000g/`](../results/ancestry_pcs_1000g/) and [`results/ancestry_pcs/`](../results/ancestry_pcs/), from the pipeline.
- `figures/manhattan_*.png`, redrawn by [`make_figures.py`](make_figures.py) from the same result tables.

*Research and educational output; not medical advice. No patient data: synthetic or open-access 1000 Genomes only.*
