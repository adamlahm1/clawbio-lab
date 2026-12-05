# GWAS Report — PLINK2 QC + REGENIE Association

**Generated**: 2026-12-05 09:45:13 UTC
**Input**: /home/user/clawbio-lab/results/ancestry_pcs/sim/cohort
**Trait**: Y (quantitative)
**Mode**: Live

## QC Summary

- Variants before QC: 20000
- Variants after QC: 18706
- Samples before QC: 1580
- Samples after QC: 1580

## Association Results Summary

- Total variants tested: 19999
- Lambda GC: 1.3340
- Genome-wide significant (P < 5e-8): 6
- Suggestive (P < 1e-5): 28

## Lead Variants (P < 5e-8)

| CHR | POS | ID | A1 | BETA | SE | P |
|-----|-----|----|----|------|----|---|
| 2 | 27100000 | snp2_27100000 | A | 0.4016 | 0.0350 | 1.83e-30 |
| 8 | 8550000 | snp8_8550000 | A | -0.2760 | 0.0340 | 4.61e-16 |
| 6 | 15000000 | snp6_15000000 | A | -0.2725 | 0.0420 | 9.03e-11 |
| 9 | 70650000 | snp9_70650000 | A | -0.1980 | 0.0327 | 1.34e-09 |
| 6 | 21700000 | snp6_21700000 | A | 0.2249 | 0.0402 | 2.16e-08 |
| 6 | 74300000 | snp6_74300000 | A | 0.1750 | 0.0318 | 3.87e-08 |

## Methodology

Genotype QC was performed with PLINK2 (Chang et al., GigaScience 2015). 
Association testing used REGENIE's two-step whole-genome regression 
(Mbatchou et al., Nature Genetics 2021): Step 1 fits a ridge regression 
model with LOCO predictions; Step 2 tests each variant conditional on 
the Step 1 polygenic background.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
