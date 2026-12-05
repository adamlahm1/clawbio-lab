# GWAS Report — PLINK2 QC + REGENIE Association

**Generated**: 2026-12-05 08:18:19 UTC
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
- Lambda GC: 1.0182
- Genome-wide significant (P < 5e-8): 2
- Suggestive (P < 1e-5): 7

## Lead Variants (P < 5e-8)

| CHR | POS | ID | A1 | BETA | SE | P |
|-----|-----|----|----|------|----|---|
| 2 | 27100000 | snp2_27100000 | A | 0.4083 | 0.0339 | 2.56e-33 |
| 8 | 8550000 | snp8_8550000 | A | -0.2836 | 0.0324 | 2.06e-18 |

## Methodology

Genotype QC was performed with PLINK2 (Chang et al., GigaScience 2015). 
Association testing used REGENIE's two-step whole-genome regression 
(Mbatchou et al., Nature Genetics 2021): Step 1 fits a ridge regression 
model with LOCO predictions; Step 2 tests each variant conditional on 
the Step 1 polygenic background.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
