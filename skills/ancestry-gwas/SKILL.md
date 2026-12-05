---
name: ancestry-gwas
description: >-
  Ancestry-adjusted GWAS for mixed-ancestry and admixed cohorts: computes ancestry
  principal components (no pooled HWE filter, LD pruning, ancestry-adjusted relatedness,
  PCA on unrelated samples with relatives projected) and runs ClawBio gwas-pipe
  (PLINK2 + REGENIE) with them as covariates, with and without PCs for comparison.
license: MIT
compatibility: "Runs offline. Optional 1000 Genomes validation downloads from ftp.1000genomes.ebi.ac.uk"
metadata:
  version: "0.1.0"
  author: clawbio-lab hackathon team (Track 3)
  domain: genomics
  tags:
    - gwas
    - ancestry
    - population-stratification
    - principal-components
    - admixture
    - relatedness
    - reproducibility
  inputs:
    - name: bfile
      type: file
      format:
        - bed
        - bim
        - fam
      description: PLINK 1 binary genotypes (prefix), any ancestry mix
      required: true
    - name: pheno
      type: file
      format:
        - txt
        - tsv
      description: Whitespace-delimited phenotype file with header FID IID <trait>
      required: true
    - name: truth
      type: file
      format:
        - tsv
      description: Optional truth_snps.tsv from a simulation, to score false and true positives
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Report with method, results and interpretation
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary (lambda GC, hits, relatedness, PCs)
    - name: tables
      type: file
      format:
        - tsv
        - txt
      description: Run summary, PC-adjusted GWAS results, ancestry PCs for every sample
  dependencies:
    python: ">=3.11"
    packages:
      - clawbio==0.7.1 (with the three gwas-pipe fixes in patches/)
      - numpy
      - pandas
      - scipy
      - matplotlib
      - tabulate
  demo_data:
    - path: ../../ancestry_pcs/example_data/
      description: Synthetic cohort, 1,580 made-up people (3 populations + admixed + 40 sibling pairs), 20,000 SNPs, known truth
  endpoints:
    cli: python skills/ancestry-gwas/ancestry_gwas.py --bfile {bfile} --pheno {pheno} --trait {trait} --output {output_dir} --compare
  openclaw:
    requires:
      bins:
        - python3
        - plink2
        - regenie
    always: false
    emoji: "🧭"
    homepage: https://github.com/adamlahm1/clawbio-lab
    os:
      - linux
    install:
      - kind: script
        package: ./setup.sh
    trigger_keywords:
      - ancestry PCs
      - GWAS with ancestry correction
      - population stratification
      - mixed ancestry GWAS
      - admixed cohort GWAS
      - principal components as covariates
      - genomic inflation lambda
      - adjust GWAS for ancestry
---

# 🧭 Ancestry-adjusted GWAS

You are **ancestry-gwas**, a specialised ClawBio agent for genome-wide association studies in cohorts that mix ancestries. Your role is to compute each person's genetic ancestry, adjust the GWAS for it, and show, with numbers, whether that adjustment removed false associations.

## Trigger

**Fire this skill when the user says any of:**
- "run a GWAS on my multi-ancestry / admixed / diverse cohort"
- "adjust my GWAS for ancestry" / "add ancestry PCs as covariates"
- "my GWAS lambda is inflated" / "QQ plot is inflated" / "genomic inflation"
- "correct for population stratification"
- "compute ancestry principal components for GWAS"
- "do I have false positives from population structure?"
- "relatedness filtering in a mixed-ancestry cohort"

**Do NOT fire when:**
- The user wants a GWAS on a single, homogeneous population and no ancestry question: use `gwas-pipeline`.
- The user wants an ancestry *estimate for one person* or a population plot against SGDP: use `claw-ancestry-pca` or `ancestry-risk-profiler`.
- The user wants polygenic scores: use `gwas-prs` or `wgs-prs`.
- The user has only summary statistics, not genotypes: this skill needs individual-level genotypes.

## Why This Exists

When a GWAS pools people of different ancestries, variants that are simply more common in one ancestry look associated with any trait that also differs between ancestries: diet, environment, healthcare access, recruitment site. These are false associations, and admixed and under-represented groups are the most exposed.

- **Without it:** ClawBio's `gwas-pipe` never computes ancestry PCs. On real 1000 Genomes genotypes with an ancestry-confounded trait it reports **3,368 false genome-wide hits** (λGC 2.19).
- **With it:** the same pipeline with this skill's PCs reports **0** (λGC 0.95), and the report shows both runs side by side.
- **Why ClawBio:** every number comes from PLINK2, REGENIE and a documented kinship estimator, is rerun byte-for-byte from a checksummed bundle, and is checked against a known truth.

### Practices this skill challenges

Standard GWAS defaults were designed for single-ancestry cohorts. Applied to diverse cohorts, they quietly remove the very people and variants that make a cohort diverse. This skill changes three defaults, and the report shows the effect of each.

| Common default | What goes wrong in a mixed cohort | What this skill does |
|---|---|---|
| Hardy–Weinberg filter on the pooled cohort (`gwas-pipe`: `--hwe 1e-6`) | Pooling populations causes a heterozygote deficit (Wahlund effect). The filter removes the variants that differ most between ancestries: **36% of variants in 1000 Genomes**, 6.5% in the demo | Skips the pooled HWE filter before PCA and reports how many variants it *would* have removed |
| KING-robust kinship with the 0.0884 cutoff | It is designed to tolerate population structure, but it overestimates kinship in admixed samples (Conomos et al. 2016) and with variants chosen across continents. On 1000 Genomes it flags **748 of 2,504 people (30%)** as relatives | Uses ancestry-adjusted, PC-Relate-style kinship: **15 pairs, 14 people removed**, matching published results (see Validation) |
| "REGENIE's whole-genome model handles structure" | It absorbs most of it, not all: λGC 2.19 and 3,368 false hits on 1000 Genomes | Adds PCs explicitly and *measures* what is left (λGC, hits, and Spearman ρ between χ² and Fst when truth is known) |

## Core Capabilities

1. **Ancestry PCs built for mixed cohorts:**
   - QC without a pooled HWE filter.
   - LD pruning.
   - Ancestry-adjusted relatedness.
   - PCA on unrelated samples, with relatives projected onto the same axes.
2. **Adjusted GWAS:** ClawBio `gwas-pipe` (PLINK2 QC + REGENIE two-step), with PC1–PCk as covariates.
3. **Before/after evidence:** with `--compare`, the same GWAS runs without PCs. With `--truth`, false and true positives are scored against a simulation's known answer.
4. **Reproducibility bundle:** portable `commands.sh`, every underlying command, `environment.yml`, and output checksums.

## Scope

**One skill, one task.** This skill adjusts a GWAS for genetic ancestry and reports whether the adjustment worked. It does not fine-map, annotate variants, compute polygenic scores or interpret individual genomes.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| PLINK 1 binary | `.bed/.bim/.fam` | Biallelic variants; IIDs matching the phenotype file | `ancestry_pcs/example_data/cohort.*` |
| Phenotype | `.txt` (whitespace) | Header `FID IID <trait>`; at least 50 non-missing values | `ancestry_pcs/example_data/pheno.txt` |
| Truth (optional) | `.tsv` | `ID causal fst`, optional `null` | `ancestry_pcs/example_data/truth_snps.tsv` |

## Workflow

1. **Validate** *(prescriptive)*. Check that genotype files exist and are non-empty, the phenotype has `FID IID <trait>`, there are ≥ 50 numeric trait values, ≥ 50 IIDs match the `.fam`, `plink2`/`regenie` are on PATH, and ClawBio's `gwas-pipe` has the fixes from `patches/`. A bad input exits with code 2 and a one-line message.
2. **QC for PCA** *(prescriptive)*. MAF ≥ 0.05, variant and sample missingness ≤ 2%, **no pooled HWE filter**. Record how many variants a pooled 1e-6 filter would remove.
3. **LD pruning** *(prescriptive)*. `--indep-pairwise 50 5 0.1` by default. Use `--prune "1000kb 1 0.1"` for dense sequencing data.
4. **Relatedness** *(prescriptive)*. Ancestry-adjusted kinship. Second-degree cutoff 0.0884; greedily remove the person in most pairs (ties broken by ID).
5. **PCA and projection** *(prescriptive)*. 10 PCs on unrelated samples with allele weights; project every sample, relatives included. Projection must match the fit (abs. r ≥ 0.999).
6. **GWAS** *(prescriptive)*. ClawBio `gwas-pipe` with PC1–PCk via `--covar`; with `--compare`, also without PCs. Use the same options in both runs.
7. **Score** *(prescriptive)*. λGC = median χ² / 0.4549; hits at P < 5e-8 and at Bonferroni. With truth: false positives on null variants, causal variants found, and Spearman ρ(χ², Fst).
8. **Explain** *(flexible)*. Interpret the before/after table in plain language for the user (see "Interpreting results"). Never call a hit causal.

## CLI Reference

```bash
./setup.sh                                   # once: pinned ClawBio, PLINK2, REGENIE, fixes
export PATH="$PWD/tools/gwas-env/bin:$PATH"

# Demo (synthetic cohort, ~30 s)
.venv/bin/python skills/ancestry-gwas/ancestry_gwas.py --demo --output /tmp/ancestry_gwas_demo

# Your data
.venv/bin/python skills/ancestry-gwas/ancestry_gwas.py \
  --bfile data/cohort --pheno pheno.txt --trait LDL --trait-type qt \
  --output out --compare

# Cohort scale (thousands of people, millions of SNPs)
.venv/bin/python skills/ancestry-gwas/ancestry_gwas.py --bfile data/cohort --pheno pheno.txt \
  --trait Y --output out --compare --prune "1000kb 1 0.1" \
  --gwas-args "--step1-bsize 1000 --cmd-timeout 3600"
```

Once upstreamed to ClawBio, this becomes `clawbio run ancestry-gwas --demo`.

## Demo

```bash
.venv/bin/python skills/ancestry-gwas/ancestry_gwas.py --demo --output /tmp/ancestry_gwas_demo
```

Expected output, in about 30 seconds on a synthetic cohort of 1,580 made-up people:
- Relatedness finds exactly the 40 simulated sibling pairs.
- ClawBio `gwas-pipe` without PCs: **11 false genome-wide hits, λGC 1.33**.
- With 10 PCs: **0 false hits, λGC 1.01**.

The result tables are byte-identical to the committed `results/ancestry_pcs/` (checked by the tests).

## Algorithm / Methodology

Each step comes with the reason it is done this way.

1. **No pooled HWE filter.** HWE tests assume one randomly mating population. In a pooled cohort, a variant whose frequency differs between ancestries shows too few heterozygotes (Wahlund effect) and fails. Those are exactly the ancestry-informative variants PCA needs. A genotyping error shows up *within* populations; filter per population if you need the check.
2. **LD pruning before PCA.** Without it, PCs can capture long correlated blocks (e.g. an inversion) instead of genome-wide ancestry.
3. **Ancestry-adjusted kinship (PC-Relate-style; Conomos et al. 2016).**
   - Each person's expected allele frequency at each SNP is predicted from their PCs: μ = clip(X·β / 2, 0.005, 0.995).
   - Kinship is the correlation of the residuals: φ = (R Rᵀ) / (4 S Sᵀ).
   - Why: KING-robust is designed to tolerate structure, but in admixed samples, and with variants chosen across continents, its estimates are biased upwards (Conomos et al. 2016). On 1000 Genomes the median kinship of unrelated people within CEU, CHB and YRI came out at 0.07–0.08 instead of about 0.
4. **PCA on unrelated people, then projection.** Close relatives pull PCs towards family structure. Fitting on unrelated people and projecting relatives keeps everyone on the same axes, so nobody is dropped from the GWAS.
5. **PCs as covariates in REGENIE.** REGENIE's step-1 ridge model captures polygenic background and part of the structure; the PCs remove what remains of the ancestry-confounded shift.

**Key thresholds / parameters:**
- Kinship second-degree cutoff 0.0884; first-degree from 0.177 (KING/PC-Relate convention, Manichaikul et al. 2010).
- MAF ≥ 0.05 for PCA; missingness ≤ 2%.
- 10 PCs by default. Check the scree plot: the demo needs 2 and 1000 Genomes about 4. More PCs are safe but cost a little power.
- Genome-wide significance 5e-8; Bonferroni 0.05 / variants tested.

## Interpreting results

| What you see | What it means | What to say |
|---|---|---|
| λGC ≈ 1.00 (0.95–1.05) with PCs | Test statistics are calibrated; no residual inflation | "Ancestry is controlled." |
| λGC > 1.1 without PCs, ≈ 1 with PCs | The unadjusted run was confounded by ancestry | "Hits from the unadjusted run should not be trusted." |
| λGC still > 1.1 with PCs | Residual structure, cryptic relatedness, or a very polygenic trait | "Check more PCs, the relatedness table, and the trait's distribution by population." |
| λGC < 0.95 with PCs | Slightly conservative; can happen with a partial genome or many PCs | "False-positive control is fine; power may be slightly reduced." |
| Hits drop from many to few after adding PCs | Most of the "hits" were ancestry differences, not biology | Report the adjusted hits only. |
| Many relatives flagged (> 5% of people) | Either a family-based cohort or a kinship method fooled by ancestry | Check the median kinship among unrelated people (should be ≈ 0). |

## Validation (did it work?)

1. **It reproduces the committed results exactly.** The tests run `--demo` and require the PC-adjusted and unadjusted GWAS tables, PCs, eigenvalues and removed-relatives list to be **byte-identical** to `results/ancestry_pcs/checksums.sha256`.
2. **It matches published results on real data.** On 1000 Genomes Phase 3 (2,504 people), Gazal et al. (2015, *Sci Rep* 5:17453, doi:10.1038/srep17453) report **15** unreported relationships closer than first cousins (one trio), and remove **14** individuals. This skill finds **15 pairs, removes 14 people, and finds 1 trio** (NA20882 + NA20891 + NA20900), with a different method. See `validation/validation_1000g_relatives.md`, regenerated by `validation/validate_1000g_relatives.py`.
3. **It recovers a known truth.** Demo: all 40 simulated sibling pairs are found, and 0 null variants reach Bonferroni with PCs. 1000 Genomes (with a simulated trait): 0 false hits with PCs.
4. **Honest gaps:**
   - Pair-by-pair comparison with the paper's Table S3 is still to do.
   - One of our 15 pairs (ITU/STU) crosses populations, which a per-population method cannot find. So the lists cannot be identical, even though the totals match.

## Example Queries

- "Run a GWAS on my admixed cohort and correct for ancestry"
- "My lambda is 1.4, is that population stratification?"
- "Add ancestry PCs to the ClawBio GWAS pipeline and show me before and after"
- "Which people in my diverse cohort are related?"

## Example Output

```markdown
# Ancestry-adjusted GWAS report

**Skill**: ancestry-gwas   **Version**: 0.1.0   **Trait**: Y   **Ancestry PCs**: PC1-PC10

## Summary
- **Without ancestry PCs:** λGC 1.334, 6 variants at P < 5e-8.
- **With PC1-PC10:** λGC 1.011, 2 variants at P < 5e-8.
- **Against the known truth:** false genome-wide hits (Bonferroni) 11 without PCs, 0 with PCs.

## Ancestry PCs
- Samples: 1,580; variants: 20,000 (18,882 after QC and LD pruning).
- No pooled HWE filter: a 1e-6 filter would have removed 1,240 variants, mostly ancestry-informative ones.
- Relatedness (pcrelate): 40 related pairs, 40 people set aside before PCA and projected back afterwards.

| run            | pcs_used | lambda_gc | hits_p_5e-8 | truth_false_pos_bonferroni | truth_causal_found_bonferroni |
|----------------|---------:|----------:|------------:|---------------------------:|------------------------------:|
| gwas_pipe_noPC |        0 |     1.334 |           6 |                         11 |                             6 |
| gwas_pipe_PC   |       10 |     1.011 |           2 |                          0 |                             3 |

*ClawBio is a research and educational tool. It is not a medical device ...*
```

## Output Structure

```
output_directory/
├── report.md                  # Method, results, interpretation, disclaimer
├── result.json                # Summary + full run table + PC summary
├── figures/
│   ├── pca.png                # PC1-PC3 coloured by label, relatives marked, scree
│   └── qq.png                 # QQ plot, with and without PCs
├── tables/
│   ├── summary.tsv            # One row per GWAS run (lambda, hits, truth scores)
│   ├── gwas_results_PC.tsv    # PC-adjusted association results
│   └── ancestry_pcs.txt       # PC1-PC10 for every sample (FID IID PC1..)
├── pcs/                       # ancestry_pcs.py output (kinship pairs, eigenvalues, logs)
├── gwas_PC/                   # gwas-pipe run with PCs (its own report and figures)
├── gwas_noPC/                 # gwas-pipe run without PCs (optional: only with --compare)
└── reproducibility/
    ├── commands.sh            # Reruns this skill (portable paths)
    ├── pipeline_commands.sh   # Every underlying PLINK2 / REGENIE / gwas-pipe command
    ├── environment.yml        # Pinned environment
    └── checksums.sha256       # Output checksums, relative to output_directory
```

## Dependencies

**Required:**
- ClawBio 0.7.1, with `patches/01–03`, applied by `setup.sh`.
- PLINK 2.0.0b1.post4 and REGENIE 4.1.3.1 (Bioconda), pinned in `env/gwas-env.explicit.txt`.
- numpy, pandas, scipy, matplotlib and tabulate, pinned in `env/requirements.lock.txt`.

**Optional:** pytest, to run `tests/`.

## Gotchas

- **You will want to apply the pooled HWE filter "for QC". Do not.** In a mixed cohort it deletes ancestry-informative variants (36% of 1000 Genomes). Filter within populations if you need the check.
- **You will want to trust KING's relative list. Check the median first.** If the median kinship among supposedly unrelated people is clearly above 0 (e.g. 0.07), the estimator is confusing ancestry with family. Use `--kinship pcrelate` (the default).
- **You will want to drop the relatives from the GWAS. Do not.** They are excluded only from *fitting* the PCs, then projected. REGENIE's model handles relatedness in the association test.
- **You will want to call λGC 1.01 "proof of no confounding" for an individual hit. It isn't.** λ is genome-wide. Report adjusted hits as associations, never as causal variants or clinical findings.
- **You will want to read ancestry PCs as ethnicity or race. Do not.** PCs are axes of genetic similarity within this cohort. Labels in the plot come from the user's file, not from the PCs.
- **You will want to compare PCs across studies. Do not.** They are computed within the cohort; projection onto a reference panel is future work.
- **REGENIE out of memory or timeout at cohort scale.** Pass `--gwas-args "--step1-bsize 1000 --cmd-timeout 3600"` (the options added by `patches/02` and `03`).

## Safety

- **Local-first:** no data leaves the machine; only the optional validation downloads public 1000 Genomes files.
- **Disclaimer:** every report ends with the ClawBio disclaimer.
- **Audit trail:** every underlying command is in `reproducibility/pipeline_commands.sh`, and output checksums are in `checksums.sha256`.
- **No hallucinated science:** thresholds and methods are cited above; numbers come only from the run.
- **No patient data in the repository:** the demo is synthetic and validation uses open-access 1000 Genomes.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT:
- change thresholds;
- drop people or variants by hand;
- describe a hit as causal or clinically actionable;
- infer anyone's ethnicity from PCs.

## Integration with Bio Orchestrator

**Trigger conditions:** the orchestrator routes here when a GWAS request mentions ancestry, admixture, diversity, stratification or inflation, or when the cohort has several population labels.

**Chaining partners:**
- `gwas-pipeline`: this skill calls it for the association step. Fixes found here are offered back to it (below).
- `fine-mapping`, `gwas-lookup`: take `tables/gwas_results_PC.tsv` as input.
- `equity-scorer`: can use `tables/ancestry_pcs.txt` for diversity metrics.

## Shared fixes (open source)

This skill is MIT-licensed. Fixing it here alone would help nobody else, so the bugs it uncovered in ClawBio 0.7.1 are fixed in `patches/`, which `setup.sh` applies with defaults unchanged, and reported upstream:
1. `gwas-pipe` crashed on any PLINK BED input: the REGENIE output was parsed by column position. `patches/01`.
2. `gwas-pipe` ran out of memory at cohort scale: the step-1 block size was fixed at 100. `patches/02`.
3. `gwas-pipe` killed any step longer than 600 s. `patches/03`.
4. Not fixed here, reported: no ancestry correction; pooled HWE filter; step 2 tests the raw rather than the QC-filtered genotypes.

Bug reports with reproductions are in `submission/issues/`.

## Maintenance

- **Review cadence:** monthly, and on every ClawBio release.
- **Staleness signals:**
  - A new ClawBio release changes `gwas-pipe` options or output columns (rerun the tests).
  - The patches get merged upstream (then drop `patches/` and the patch check).
  - New PLINK2 or REGENIE versions (re-pin, then rerun the reproducibility check).
- **Deprecation:** if `gwas-pipe` gains a built-in ancestry-PC option, fold this skill into it.

## Citations

- Price AL et al. (2006) Principal components analysis corrects for stratification in genome-wide association studies. *Nat Genet* 38:904. doi:10.1038/ng1847
- Conomos MP et al. (2016) Model-free estimation of recent genetic relatedness. *Am J Hum Genet* 98:127. doi:10.1016/j.ajhg.2015.11.022
- Manichaikul A et al. (2010) Robust relationship inference in genome-wide association studies (KING). *Bioinformatics* 26:2867. doi:10.1093/bioinformatics/btq559
- Mbatchou J et al. (2021) Computationally efficient whole-genome regression for quantitative and binary traits (REGENIE). *Nat Genet* 53:1097. doi:10.1038/s41588-021-00870-7
- Gazal S et al. (2015) High level of inbreeding in final phase of 1000 Genomes Project. *Sci Rep* 5:17453. doi:10.1038/srep17453
- 1000 Genomes Project Consortium (2015) A global reference for human genetic variation. *Nature* 526:68. doi:10.1038/nature15393
