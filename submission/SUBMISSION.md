# Submission: Ancestry-aware, rerunnable GWAS

**Track 3: Omics in under-represented populations**
**Challenge:** produce an association report another team can rerun and get the same numbers.
**Repository:** https://github.com/adamlahm1/clawbio-lab
**Team:** P1 (lead), Collaborator (engineering), Collaborator (validation)

> Final. The two ClawBio bug reports are linked as drafts in this repository; swap in the ClawBio issue URLs once they are filed.

---

## The problem (in 2 sentences)

When a GWAS pools people of different ancestries, DNA variants that are simply more common in one ancestry look linked to any trait that also differs between ancestries, giving false hits. Mixed-ancestry and under-represented groups are most exposed, and ClawBio's GWAS pipeline (`gwas-pipe`) has no step to correct for ancestry.

## What we built

An **ancestry-PC step for ClawBio's `gwas-pipe`**, tested where the right answer is known.

1. **Ancestry PCs done carefully for mixed cohorts.** QC skips the pooled Hardy–Weinberg filter, which deletes the variants that separate ancestries. Relatives are found with an **ancestry-adjusted** kinship method, PCA is run on unrelated people, and relatives are projected onto the same axes.
2. **A GWAS with and without the PCs**, scored against the truth: false hits, genomic inflation (λ), and true hits found.
3. **A one-command rerun** that must reproduce committed SHA-256 checksums **byte for byte**. It uses pinned ClawBio, PLINK2 and REGENIE versions and fixed seeds.
4. **A ClawBio skill, `ancestry-gwas`** (`skills/ancestry-gwas/`), built from ClawBio's official skill template:
   - **`SKILL.md` carries the methods, with the reasoning behind each step**, a guide to interpreting results, and pitfalls.
   - **Each run writes a plain-language report**, a `result.json`, figures and a reproducibility bundle.
   - The demo takes about 30 s: `python skills/ancestry-gwas/ancestry_gwas.py --demo --output demo`. It becomes `clawbio run ancestry-gwas --demo` once accepted upstream.
   - **10 tests.** They cover byte-identical reproduction of our results, removal of confounding against the known truth, clean errors on bad input, and the published-results check.

## Data (no patient data)

- **Synthetic cohort:** 1,580 made-up people from three populations, plus an admixed group and 40 sibling pairs, with 20,000 SNPs and a trait confounded by ancestry. It's in the repository and checksum-verified.
- **Real, open-access genotypes:** **1000 Genomes Phase 3**, with 2,504 people from 26 populations and 2.29 M SNPs on chromosomes 15–22. Its admixed groups include African-American, Afro-Caribbean, Mexican, Puerto Rican, Colombian and Peruvian samples. A simulated trait is added on top, so the truth is known. The data downloads automatically and is checked against pinned checksums.

## Results

| False genome-wide hits (λGC) | Synthetic | Real 1000 Genomes genotypes |
|---|---|---|
| Linear regression, no correction | 5,618 (18.5) | 659,746 (56.6) |
| **ClawBio `gwas-pipe` as shipped** | **11** (1.33) | **3,368** (2.19) |
| **ClawBio `gwas-pipe` + our ancestry PCs** | **0** (1.01) | **0** (0.95) |

**Second finding: the standard relatedness check fails on diverse data.** KING-robust, the usual relatedness check, flagged **748 of 2,504 people (30%)** in 1000 Genomes as relatives, which would remove them from the PCA. Our ancestry-adjusted kinship finds the **15** genuinely related pairs and removes **14 people**. These are mostly in the admixed and South Asian groups (ASW, GIH, STU), the very groups a naive pipeline would discard.

**It matches published results.** Gazal et al. 2015 (*Sci Rep* 5:17453, [doi:10.1038/srep17453](https://doi.org/10.1038/srep17453)) report **15** unreported close relationships among the same 2,504 people, including one trio, and remove **14** individuals; they used a different method. Our skill finds **15 pairs, removes 14 people, and finds 1 trio**. The totals match, but not necessarily pair for pair: one of our pairs crosses two populations, which their per-population search couldn't find. A rerunnable check is in `skills/ancestry-gwas/validation/`.

**How many PCs are needed: K − 1, as theory predicts.** A collaborator's independent sweep adjusted the plain linear GWAS for k = 0 to 10 PCs:
- **Synthetic, 3 populations:** λ 18.5 at k = 0 and 9.9 at k = 1. At **k = 2** it falls to 1.03 with **0** false hits, and stays flat up to k = 10.
- **1000 Genomes, 5 continental groups:** at k = 2, λ is still 1.33 with **444** false hits. At **k = 4**, λ is 1.00 with **0** false hits, and it stays there at k = 6 and 10.

These match the eigenvalue gaps (2 and 4 strong PCs). Our fixed **10 PCs** leaves a margin at no measurable cost: λ 0.99 and 0 false hits on 1000 Genomes. Results: `results/p3_validation/`.

## Another team gets the same numbers

```bash
git clone https://github.com/adamlahm1/clawbio-lab && cd clawbio-lab
./setup.sh                     # pinned ClawBio 0.7.1, PLINK2, REGENIE, plus our fixes
ancestry_pcs/check_done.sh     # runs everything twice, checks all done criteria
ancestry_pcs/run_1000g.sh      # optional: real data, ~3 GB, ~40 min
```

- **Our own reruns:** two runs on our machine reproduced all 14 checksummed outputs for each dataset, byte for byte. For 1000 Genomes this includes the 1.4 GB genotype file and all four GWAS tables.
- **Independent rerun on another machine:** GitHub's automatic checks rebuild the environment from scratch on GitHub's own machine for every pull request. They reproduced **all 14 committed synthetic-data outputs byte for byte** ([run](https://github.com/adamlahm1/clawbio-lab/actions/runs/47524438537)).
- **Independent rerun of the real 1000 Genomes analysis by a collaborator, on their own machine (Windows, WSL2):** from a fresh clone and `./setup.sh`, the full 40-minute analysis reproduced **all 14 of 14 checksummed outputs byte for byte**. These include the 1.4 GB genotype file, the PCs, the relatives list and all four GWAS tables. All 9 input checksums verified, and the same pinned versions (`results/p3_validation/1000g/`).
- **So the numbers are identical on three machines:** ours, GitHub's and a collaborator's. The collaborator's PC sweep also reran on our machine to identical tables (1000 Genomes sweep in 76 s).

## Definition of done

These 8 criteria are checked automatically by `ancestry_pcs/check_done.sh`; see `PROJECT.md` §4:

1. Synthetic data is intact.
2. PCs are correct: siblings are removed, projection matches with abs. r ≥ 0.999, and there is no pooled HWE filter.
3. `gwas-pipe` runs on BED input.
4. With PCs there is no confounding: λ is 0.95–1.05, there are 0 false hits, and the abs. correlation between association strength and Fst is below 0.05.
5. Without PCs, the problem shows.
6. Results are byte-identical on rerun.
7. There's a write-up for experts and non-experts.
8. The result holds on real 1000 Genomes data.

**All pass, on every pull request.** GitHub's automatic checks (`.github/workflows/check.yml`) run them together with the skill's tests.

## Contributions back to ClawBio

The skill is **open source (MIT)**. It also challenges three default practices that remove diversity from a cohort:
- the pooled Hardy–Weinberg filter, which removed 36% of variants in 1000 Genomes;
- KING on diverse data, which flagged 30% of people as relatives;
- the assumption that REGENIE handles population structure on its own, which left 3,368 false hits.

The skill reports the effect of each one in every run.

We found and patched three bugs in `gwas-pipe` (ClawBio 0.7.1):

1. **It crashes on any PLINK BED input.** The REGENIE output is parsed by column position, which only fits BGEN input, and the bundled demo uses BGEN, so this went unnoticed.
2. **It runs out of memory at cohort scale** because of REGENIE's fixed block size.
3. **It kills any step that runs longer than 10 minutes.**

Bug reports for ClawBio (ready to file upstream):
- [gwas-pipe crashes on BED input](https://github.com/adamlahm1/clawbio-lab/blob/main/submission/issues/1-gwas-pipe-bed-input-crash.md)
- [gwas-pipe has no ancestry correction; its pooled HWE filter removes 36% of 1000 Genomes variants](https://github.com/adamlahm1/clawbio-lab/blob/main/submission/issues/2-gwas-pipe-no-ancestry-correction.md)

## Limitations (honest)

- **The trait is simulated**, both on the synthetic cohort and on 1000 Genomes; the 1000 Genomes genotypes themselves are real. Effects are the same in every ancestry.
- **Only chromosomes 15–22** of 1000 Genomes were used. With PCs, REGENIE is slightly conservative (λ 0.95).
- **PCs are computed within the cohort**, not projected onto a global reference panel.
- **Power is low**, as expected for this design: 3–7 causal variants found, with and without PCs. The point is the false-hit control, not discovery.

*Research and educational output; not medical advice.*
