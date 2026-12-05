# GWAS Report — PLINK2 QC + REGENIE Association

**Generated**: 2026-12-05 07:39:01 UTC
**Input**: /home/user/clawbio-lab/.venv/lib/python3.13/site-packages/clawbio/skills/gwas-pipeline/example_data/example
**Trait**: Y1 (binary)
**Mode**: Demo (REGENIE example data)

## QC Summary

- Variants before QC: 1000
- Variants after QC: 1000
- Samples before QC: 500
- Samples after QC: 500

## Association Results Summary

- Total variants tested: 1000
- Lambda GC: 1.1127
- Genome-wide significant (P < 5e-8): 0
- Suggestive (P < 1e-5): 0

## Top Variants (by P-value)

| CHR | POS | ID | A1 | BETA | SE | LOG10P |
|-----|-----|----|----|------|----|--------|
| 1 | 619 | 619 | 1 | -1.5042 | 0.4307 | 3.8531 |
| 1 | 900 | 900 | 1 | 1.1083 | 0.2967 | 3.7329 |
| 1 | 93 | 93 | 1 | -0.7534 | 0.2560 | 2.6249 |
| 1 | 11 | 11 | 1 | -0.7482 | 0.2634 | 2.4777 |
| 1 | 786 | 786 | 1 | -0.9274 | 0.3394 | 2.4232 |
| 1 | 437 | 437 | 1 | 0.7105 | 0.2453 | 2.4207 |
| 1 | 406 | 406 | 1 | -0.7347 | 0.2605 | 2.4188 |
| 1 | 417 | 417 | 1 | 0.6622 | 0.2322 | 2.3365 |
| 1 | 554 | 554 | 1 | 0.8396 | 0.2929 | 2.3054 |
| 1 | 344 | 344 | 1 | 0.6523 | 0.2299 | 2.2995 |

## Methodology

Genotype QC was performed with PLINK2 (Chang et al., GigaScience 2015). 
Association testing used REGENIE's two-step whole-genome regression 
(Mbatchou et al., Nature Genetics 2021): Step 1 fits a ridge regression 
model with LOCO predictions; Step 2 tests each variant conditional on 
the Step 1 polygenic background.
 Firth logistic regression with fast approximation was used for binary traits.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
