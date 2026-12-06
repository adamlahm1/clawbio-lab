**Title:** `gwas-pipe` crashes on PLINK BED input: `parse_regenie_output` reads REGENIE columns by fixed position

---

### Summary

`gwas-pipe` (`skills/gwas-pipeline/gwas_pipeline.py`, ClawBio 0.7.1) fails on any `--bed` input. `parse_regenie_output()` reads REGENIE's results by fixed column position (`parts[12]` for LOG10P, and so on). That only fits BGEN/PGEN input, where REGENIE writes an extra `INFO` column. With BED input there is no `INFO` column, so `parts[12]` is the `EXTRA` column (`NA`). `float("NA")` raises, and **every row is silently skipped**. The Manhattan plot then crashes on an empty list.

The bundled demo uses BGEN, so it doesn't show the problem.

### Reproduce

ClawBio 0.7.1, PLINK v2.0.0-b.1.4, REGENIE v4.1.3.1. Synthetic data: 1,580 samples, 20,000 SNPs (no real people).

```bash
git clone https://github.com/adamlahm1/clawbio-lab && cd clawbio-lab
D=ancestry_pcs/example_data
python <clawbio>/skills/gwas-pipeline/gwas_pipeline.py \
  --bed $D/cohort --pheno $D/pheno.txt --trait Y --trait-type qt --output out
```

```
  File ".../gwas_pipeline.py", line 693, in run_pipeline
    manhattan_plot(results, output_dir / "figures" / "manhattan.png")
  File ".../gwas_pipeline.py", line 405, in manhattan_plot
    ax.set_xlim(min(x_positions) - 10, max(x_positions) + 10)
ValueError: min() iterable argument is empty
```

REGENIE itself succeeded: `out/step2/assoc_out_Y.regenie` has all 20,000 variants:

```
CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA
1 50000 snp1_50000 G A 0.255231 1577 ADD 0.0225169 0.0384525 0.342901 0.253242 NA
```

With BGEN input there is an `INFO` column after `A1FREQ`, which shifts `LOG10P` to position 12.

### Fix

Locate columns by header name, and keep only `TEST == ADD` rows. Here is a ready patch, tested on both BED and the BGEN demo, with demo output byte-identical to before:
https://github.com/adamlahm1/clawbio-lab/blob/main/patches/01-gwas-pipe-parse-regenie-by-header.patch

Happy to open a PR with a test, covering a BED fixture and the BGEN demo.

### Related, found at cohort scale (1000 Genomes, 2,504 samples, 2.3 M SNPs)

- **Out of memory:** step 1 uses a fixed `--bsize 100`, which makes 8,161 blocks and needs about 13 GB at level 1. Patch: [`02-gwas-pipe-expose-block-sizes.patch`](https://github.com/adamlahm1/clawbio-lab/blob/main/patches/02-gwas-pipe-expose-block-sizes.patch), which adds `--step1-bsize`/`--step2-bsize` with defaults unchanged.
- **Hard 600 s timeout:** every command is killed after 600 s, and step 1 needs about 12 minutes. Patch: [`03-gwas-pipe-configurable-timeout.patch`](https://github.com/adamlahm1/clawbio-lab/blob/main/patches/03-gwas-pipe-configurable-timeout.patch), which adds `--cmd-timeout`.

Found during the ClawBio hackathon (Track 3).
