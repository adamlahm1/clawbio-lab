# clawbio-lab

Setup and first demo runs of [ClawBio](https://github.com/ClawBio/ClawBio) 0.7.1, in preparation for the ClawBio hackathon (Track 3: Omics in under-represented populations, GWAS + PCA).

**Hackathon project:** see [`PROJECT.md`](PROJECT.md) for the brief, example data, starting skill and definition of done. [`ancestry_pcs/`](ancestry_pcs/README.md) computes ancestry PCs, runs the GWAS with and without them on a simulated mixed-ancestry cohort, and checks the results reproduce exactly.

## Rebuild the environment (Linux x86_64)

```bash
./setup.sh
source .venv/bin/activate
export PATH="$PWD/tools/gwas-env/bin:$PATH"
```

`setup.sh` installs:
- ClawBio and its Python dependencies into `.venv/`, pinned by `env/requirements.lock.txt`
- PLINK 1.9, PLINK2 (2.0.0b1.post4) and REGENIE (4.1.3.1) from Bioconda into `tools/gwas-env/`, pinned by `env/gwas-env.explicit.txt`
- the REGENIE example genotype files that the `gwas-pipe` demo needs, checked against `env/regenie_example.sha256`
- the fixes in `patches/` to the installed ClawBio

A clean rebuild reproduced `output/gwas-pipe_20261205_073854/tables/gwas_results.tsv` byte for byte.

## Runs

| Folder | Command | What it is |
|---|---|---|
| `output/pharmgx_20261205_065756/` | `clawbio run pharmgx --demo` | Pharmacogenomics report on the Corpasome demo genome |
| `output/gwas-pipe_20261205_073854/` | `clawbio run gwas-pipe --demo` | PLINK2 QC + REGENIE GWAS on REGENIE's example data (500 samples, 1,000 variants) |
| `output/ancestry-pca_demo/` | `python <clawbio>/skills/claw-ancestry-pca/ancestry_pca.py --demo --output output/ancestry-pca_demo` | PCA on a synthetic 50-sample, 5-population VCF |

## Issues found in ClawBio 0.7.1

**Install / packaging**
- `gwas-pipe` needs `plink2` and `regenie`, but nothing installs them. The suggested conda command hard-codes `CONDA_SUBDIR=osx-64`.
- The `gwas-pipe` demo's genotype files (`example.bed/.bim/.fam/.bgen`) are missing from the pip package, so `--demo` fails.
- `claw-ancestry-pca` is not registered with `clawbio run`.

**gwas-pipe**
- Crashes on any user-supplied BED input: the REGENIE results parser reads columns by fixed position, which only fits BGEN output. Fixed in `patches/gwas-pipe-parse-regenie-by-header.patch`.
- REGENIE step 2 tests the raw genotypes, not the QC-filtered set.
- The default pooled HWE filter (1e-6) removes ancestry-informative variants in mixed-ancestry cohorts (6.5% of variants in the `ancestry_pcs` simulation).
- No ancestry PCs: the demo covariates `V1–V3` are simulated, and the pipeline never computes PCs.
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

## Hackathon idea (Track 3, rerunnable association report)

1. Compute ancestry PCs properly (LD pruning, relatedness removal, projection onto 1000 Genomes or SGDP).
2. Feed them into `gwas-pipe` as covariates; report λGC and top hits with and without PCs.
3. Ship a bundle another team can rerun to identical numbers: relative paths, input checksums, a pinned environment and fixed seeds.

*All results are research and educational outputs, not medical advice.*
