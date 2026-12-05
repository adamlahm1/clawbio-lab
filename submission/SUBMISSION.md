# Submission: Ancestry-aware, rerunnable GWAS

**Track 3: Omics in under-represented populations**
**Challenge:** produce an association report another team can rerun and get the same numbers.
**Repository:** https://github.com/adamlahm1/clawbio-lab
**Team:** P1 (lead), P2 (engineering), P3 (validation)

> Text between `[[ ]]` is filled in at 2:45, once P2's and P3's pull requests are merged. Everything else is final.

---

## The problem (in 2 sentences)

When a GWAS pools people of different ancestries, DNA variants that are simply more common in one ancestry look linked to any trait that also differs between ancestries, giving false hits. Mixed-ancestry and under-represented groups are most exposed, and ClawBio's GWAS pipeline (`gwas-pipe`) has no step to correct for ancestry.

## What we built

An **ancestry-PC step for ClawBio's `gwas-pipe`**, tested where the right answer is known.

1. **Ancestry PCs done carefully for mixed cohorts.** QC skips the pooled Hardy–Weinberg filter, which deletes the variants that separate ancestries. Relatives are found with an **ancestry-adjusted** kinship method, PCA is run on unrelated people, and relatives are projected onto the same axes.
2. **A GWAS with and without the PCs**, scored against the truth: false hits, genomic inflation (λ), and true hits found.
3. **A one-command rerun** that must reproduce committed SHA-256 checksums **byte for byte**. It uses pinned ClawBio, PLINK2 and REGENIE versions and fixed seeds.
4. **A ClawBio skill:** [[P2: `clawbio run ancestry-gwas --demo` / `skills/ancestry-gwas/`]]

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

**How many PCs are needed:** [[P3: e.g. "λ reaches ≈1 at k = 2 on synthetic data and k = 4 on 1000 Genomes; see `pc_sweep.png`"]]

## Another team gets the same numbers

```bash
git clone https://github.com/adamlahm1/clawbio-lab && cd clawbio-lab
./setup.sh                     # pinned ClawBio 0.7.1, PLINK2, REGENIE, plus our fixes
ancestry_pcs/check_done.sh     # runs everything twice, checks all done criteria
ancestry_pcs/run_1000g.sh      # optional: real data, ~3 GB, ~40 min
```

- **Our own reruns:** two runs on our machine reproduced all 14 checksummed outputs for each dataset, byte for byte. For 1000 Genomes this includes the 1.4 GB genotype file and all four GWAS tables.
- **Independent rerun in a fresh environment:** [[P3: "X of 14 files identical (synthetic), Y of 14 (1000 Genomes)", or "numerically identical to N decimal places", with the reason]]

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

**All pass.** [[P2: "CI runs them on every pull request."]]

## Contributions back to ClawBio

We found and patched three bugs in `gwas-pipe` (ClawBio 0.7.1):

1. **It crashes on any PLINK BED input.** The REGENIE output is parsed by column position, which only fits BGEN input, and the bundled demo uses BGEN, so this went unnoticed.
2. **It runs out of memory at cohort scale** because of REGENIE's fixed block size.
3. **It kills any step that runs longer than 10 minutes.**

Reported upstream:
- [[issue link: gwas-pipe crashes on BED input]]
- [[issue link: gwas-pipe has no ancestry correction; its pooled HWE filter removes 36% of 1000 Genomes variants]]

## Limitations (honest)

- **The trait is simulated**, both on the synthetic cohort and on 1000 Genomes; the 1000 Genomes genotypes themselves are real. Effects are the same in every ancestry.
- **Only chromosomes 15–22** of 1000 Genomes were used. With PCs, REGENIE is slightly conservative (λ 0.95).
- **PCs are computed within the cohort**, not projected onto a global reference panel.
- **Power is low**, as expected for this design: 3–7 causal variants found, with and without PCs. The point is the false-hit control, not discovery.

*Research and educational output; not medical advice.*
