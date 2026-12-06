# clawbio-lab: ancestry-aware, rerunnable GWAS

A [ClawBio](https://github.com/ClawBio/ClawBio) hackathon project for **Track 3: Omics in under-represented populations**, challenge: *produce an association report another team can rerun and get the same numbers.*

**In one sentence:** this project adds an ancestry-correction step to ClawBio's GWAS pipeline, shows that it removes ancestry-driven false hits on synthetic data and on real 1000 Genomes genotypes, and makes the whole analysis rerun to identical numbers with one command.

→ **[`PROJECT.md`](PROJECT.md)** has the brief, example data, starting ClawBio skill and definition of done.
→ **[`ancestry_pcs/README.md`](ancestry_pcs/README.md)** has a plain-language explanation and the full method and results.
→ **[`skills/ancestry-gwas/SKILL.md`](skills/ancestry-gwas/SKILL.md)** is the ClawBio skill: methods with reasoning, how to read the results, and the practices it challenges.
→ **[`submission/`](submission/)** has the hackathon write-up and [`SHOWCASE.md`](submission/SHOWCASE.md), the presentation page with every plot.

## The problem

When a GWAS pools people of different ancestries, DNA variants that are simply more common in one ancestry look linked to any trait that also differs between ancestries, for whatever reason. These are false alarms, and mixed-ancestry and under-represented groups are hit hardest. The standard fix is to compute each person's ancestry from their DNA (principal components, PCs) and adjust for it. ClawBio's `gwas-pipe` doesn't do this.

## What this project does

1. **Example data:**
   - **Simulated:** a cohort with **no real people in it**. It has 1,580 individuals from three populations, an admixed group and 40 sibling pairs, 20,000 SNPs, and a trait confounded by ancestry.
   - **Real:** open-access **1000 Genomes** genotypes (2,504 people, 26 populations, 2.3 million SNPs on chromosomes 15–22), with a simulated trait so the truth is still known.
2. **Ancestry PCs:**
   - QC without a pooled Hardy–Weinberg filter.
   - LD pruning.
   - Ancestry-adjusted relatedness filtering, so shared ancestry isn't mistaken for family.
   - PCA on unrelated samples, with relatives projected onto the same axes.
3. **The GWAS with and without PCs**, scored against the known truth.
4. **A one-command rerun** that must reproduce the committed checksums exactly.
5. **A ClawBio skill, `ancestry-gwas`,** that packages all of this, with tests and validation against published results.

## Current result

| False genome-wide hits (λGC) | Simulated cohort | Real 1000 Genomes genotypes |
|---|---|---|
| Linear regression, no PCs | 5,618 (18.5) | 659,746 (56.6) |
| ClawBio `gwas-pipe` as shipped (no PCs) | 11 (1.33) | 3,368 (2.19) |
| ClawBio `gwas-pipe` + ancestry PCs | **0** (1.01) | **0** (0.95) |

On real data, the standard KING relatedness check would have discarded **748 of 2,504 people (30%)** as "relatives". The ancestry-adjusted method used here finds 15 related pairs and removes 14 people. **That matches published results:** Gazal et al. 2015 ([doi:10.1038/srep17453](https://doi.org/10.1038/srep17453)) report the same totals for the same 2,504 people, using a different method.

All definition-of-done criteria in `PROJECT.md` pass. The results reproduce byte for byte:
- **On our machine:** a fresh rebuild reproduced every simulation number, and a second full run reproduced every real-data number.
- **On GitHub's machine:** the automatic checks rebuild everything from scratch for every pull request and reproduced all 14 committed simulation outputs ([run](https://github.com/adamlahm1/clawbio-lab/actions/runs/47524438537)).
- **On a collaborator's own Windows (WSL2) machine:** an independent full rerun of the 1000 Genomes analysis reproduced all 14 committed outputs byte for byte (`results/p3_validation/`).

**How many PCs are needed:** a sweep of k = 0 to 10 (`ancestry_pcs/pc_sweep.py`) shows λ reaches about 1 at k = 2 on the simulation and k = 4 on 1000 Genomes, which is K − 1 for 3 and 5 population groups. We use 10, fixed in advance.

## Quick start (Linux x86_64)

```bash
./setup.sh                          # once: pinned ClawBio, PLINK2, REGENIE + patch
ancestry_pcs/run_all.sh             # full analysis, about 15 s, writes results/ancestry_pcs/
ancestry_pcs/check_done.sh          # reruns twice and checks every done criterion
ancestry_pcs/run_1000g.sh           # optional: real 1000 Genomes data (~3 GB, ~40 min)
```

**As a ClawBio skill** (`skills/ancestry-gwas/`, ClawBio skill template, 10 tests):

```bash
export PATH="$PWD/tools/gwas-env/bin:$PATH"
.venv/bin/python skills/ancestry-gwas/ancestry_gwas.py --demo --output /tmp/ancestry_gwas_demo
.venv/bin/python skills/ancestry-gwas/ancestry_gwas.py --bfile <prefix> --pheno <pheno.txt> --trait <col> --output <dir> --compare
```

What the skill checks:

- **It reproduces our committed results:** the demo's output is byte-identical to `results/ancestry_pcs/`.
- **It matches published results:** on 1000 Genomes it finds the same number of related pairs (15) and removes the same number of people (14) as Gazal et al. 2015 ([doi:10.1038/srep17453](https://doi.org/10.1038/srep17453)). See [`skills/ancestry-gwas/validation/`](skills/ancestry-gwas/validation/validation_1000g_relatives.md).

CI (`.github/workflows/check.yml`) runs the definition of done and the skill tests on every pull request.

`setup.sh` installs:
- ClawBio 0.7.1 and its Python dependencies into `.venv/`, pinned by `env/requirements.lock.txt`.
- PLINK 1.9, PLINK2 (2.0.0b1.post4) and REGENIE (4.1.3.1) from Bioconda into `tools/gwas-env/`, pinned by `env/gwas-env.explicit.txt`.
- The `gwas-pipe` demo files that the pip package omits.
- The fixes in `patches/` to the installed ClawBio.

To use ClawBio directly afterwards: `source .venv/bin/activate && export PATH="$PWD/tools/gwas-env/bin:$PATH"`.

## Repository layout

| Path | Contents |
|---|---|
| `PROJECT.md` | Brief, example data, starting skill, definition of done |
| `skills/ancestry-gwas/` | The ClawBio skill: `SKILL.md` (methods, reasoning, interpretation), script, tests, validation against published results |
| `ancestry_pcs/` | The project: `simulate.py`, `ancestry_pcs.py`, `compare.py`, run and check scripts, README |
| `ancestry_pcs/example_data/` | The synthetic cohort, checksum-verified |
| `results/ancestry_pcs/` | Committed results, figures and `checksums.sha256` |
| `results/ancestry_pcs_1000g/` | Committed 1000 Genomes results and checksums (large files regenerated by `run_1000g.sh`) |
| `results/p3_validation/` | Independent validation: a collaborator's 1000 Genomes rerun checksums and the number-of-PCs sweep |
| `submission/` | Hackathon write-up, demo script, presentation page (`SHOWCASE.md`), figures and ClawBio issue drafts |
| `patches/` | Three fixes for ClawBio `gwas-pipe` (BED input, memory, timeout) |
| `env/`, `setup.sh` | Pinned environment and rebuild script |
| `.github/workflows/check.yml` | CI: definition of done and skill tests on every pull request |
| `LICENSE` | MIT: free to reuse, modify and share |
| `output/` | Earlier ClawBio demo runs (see below) |

## What's next

- **Before submitting:** file the two ClawBio issues (drafts in `submission/issues/`), then submit `submission/SUBMISSION.md`. Present from `submission/SHOWCASE.md`.
- **Upstream:**
  - offer `ancestry-gwas` to ClawBio as a skill, registered so that `clawbio run ancestry-gwas --demo` works;
  - get the three `gwas-pipe` patches accepted, then drop `patches/`.
- **Method:**
  - choose the number of PCs from the data (e.g. Tracy–Widom), checked against the sweep (2 and 4);
  - explain the slight deflation (λ 0.95) with REGENIE + PCs on 1000 Genomes;
  - iterative relatedness (PC-AiR + PC-Relate);
  - case-control traits; HWE filtering per population.
- **Data:**
  - a **cohort with real trait measurements**;
  - the **whole genome**, and HGDP + 1000 Genomes;
  - PCs projected onto a **global reference panel**, so PCs are comparable across studies;
  - per-ancestry reporting.
- **Reproducibility:**
  - a container, so reruns don't depend on our cloud environment;
  - a numeric-tolerance comparison alongside the exact checksums, for very different CPUs or maths libraries;
  - a pair-by-pair comparison with Gazal et al.'s Table S3;
  - unit tests for `read_bed`, `pcrelate_kinship`, `greedy_remove` and the REGENIE parser.

## Background: earlier ClawBio demo runs

These runs were made while getting to know ClawBio and choosing the project.

| Folder | Command | What it is |
|---|---|---|
| `output/pharmgx_20261205_065756/` | `clawbio run pharmgx --demo` | Pharmacogenomics report on the Corpasome demo genome |
| `output/gwas-pipe_20261205_073854/` | `clawbio run gwas-pipe --demo` | PLINK2 QC + REGENIE GWAS on REGENIE's example data (500 samples, 1,000 variants) |
| `output/ancestry-pca_demo/` | `python <clawbio>/skills/claw-ancestry-pca/ancestry_pca.py --demo --output output/ancestry-pca_demo` | PCA on a synthetic 50-sample, 5-population VCF |

A clean rebuild reproduced the `gwas-pipe` demo's `gwas_results.tsv` byte for byte.

## Issues found in ClawBio 0.7.1

**Install / packaging**
- `gwas-pipe` needs `plink2` and `regenie`, but nothing installs them. The suggested conda command hard-codes `CONDA_SUBDIR=osx-64`.
- The `gwas-pipe` demo's genotype files (`example.bed/.bim/.fam/.bgen`) are missing from the pip package, so `--demo` fails.
- `claw-ancestry-pca` is not registered with `clawbio run`.

**gwas-pipe**
- Crashes on any user-supplied BED input: the REGENIE results parser reads columns by fixed position, which only fits BGEN output. **Fixed** in `patches/01-gwas-pipe-parse-regenie-by-header.patch`.
- Runs out of memory at cohort scale: REGENIE step 1 uses a fixed block size of 100, so level 1 needs about 13 GB on 1000 Genomes. **Fixed** (made configurable) in `patches/02-gwas-pipe-expose-block-sizes.patch`.
- Kills every PLINK2/REGENIE command after 600 s; step 1 on 1000 Genomes needs about 12 minutes. **Fixed** (made configurable) in `patches/03-gwas-pipe-configurable-timeout.patch`.
- No ancestry PCs: the pipeline never computes them, and the demo covariates `V1–V3` are simulated. **Addressed by this project:** `ancestry_pcs/` and the `ancestry-gwas` skill.
- REGENIE step 2 tests the raw genotypes, not the QC-filtered set.
- The default pooled HWE filter (1e-6) removes ancestry-informative variants in mixed-ancestry cohorts: 6.5% of variants in the simulation, and 36% in 1000 Genomes.
- `commands.sh` uses absolute, machine-specific paths and records no input checksums.

**claw-ancestry-pca**
- SKILL.md describes a joint PCA against the bundled SGDP panel (PLINK, IBD relatedness filtering, a global-context panel). The code runs scikit-learn PCA on the input VCF only, with no reference panel, LD pruning or relatedness filtering. Panel D is a scree plot.
- The report's version field is empty, and the report cites SGDP even though SGDP isn't used.

**pharmgx**
- MTHFR genotype 677CC (normal) is labelled "Reduced MTHFR enzyme activity (677CT)", which puts methotrexate under "caution".
- The header says 32 SNPs, 13 genes and 59 drugs; the Methods section says 31, 12 and 51.
- CYP2B6 is listed under "Genes Not Assessed" although it is assessed.
- The terminal summary shows unassessed genes (HLA-B, HLA-A, G6PD, MT-RNR1) as "Normal".
- The reproducibility bundle only calls `pharmgx_reporter.py` and pins no versions.

*All results are research and educational outputs, not medical advice. No patient data is used: the data is synthetic or open-access 1000 Genomes genotypes.*

*Open source under the [MIT licence](LICENSE). The `patches/` modify ClawBio (also MIT) and are offered back upstream.*
