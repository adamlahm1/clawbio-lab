# Ancestry-adjusted GWAS report

**Date**: 2026-12-06 07:55 UTC
**Skill**: ancestry-gwas
**Version**: 0.1.0
**Trait**: Y
**Ancestry PCs**: PC1-PC10
**Data**: synthetic demo cohort (no real people)
**Input files**:
- `cohort.bed`: `57da8b1bc58a21113e41a0df1b46443ec380a5dc094c6be9434a0221882ed0d2`
- `cohort.bim`: `394b9c256e4d1380c1f410fcb922afcdc603566f79adc2dec6e82023ff36d25a`
- `cohort.fam`: `567397bb5c5d111cf8c7eedf6f4175a4d40b86384919ade98a11f6e1b5d130e0`
- `pheno.txt`: `4ebad927eaedcf9dc3c9b55a4d088f711bd8b274787c22ea809abc550aff1be7`

---

## Summary

- **Without ancestry PCs:** λGC 1.334, 6 variants at P < 5e-8.
- **With PC1-PC10:** λGC 1.011, 2 variants at P < 5e-8.
- **Against the known truth:** false genome-wide hits (Bonferroni) 11 without PCs, 0 with PCs.

λGC near 1.0 means the test statistics are not inflated by population structure. Hits are statistical associations, not established causal variants.

## Ancestry PCs

- Samples: 1,580; variants: 20,000 (18,882 after QC and LD pruning).
- No pooled HWE filter: a 1e-6 filter would have removed 1,240 variants, mostly ancestry-informative ones.
- Relatedness (pcrelate): 40 related pairs, 40 people set aside before PCA and projected back afterwards; median kinship among the rest -0.0003.
- Top eigenvalues: 77.1, 59.5, 1.6, 1.6, 1.6.

![Ancestry PCs](pca.png)

## GWAS runs

| run            |   pcs_used |   variants_tested |   lambda_gc |   hits_p_5e-8 |   hits_bonferroni |   truth_variants_scored |   truth_lambda_gc_null |   truth_false_pos_bonferroni |   truth_false_pos_p1e-5 |   truth_causal_found_bonferroni |   truth_causal_total |   truth_spearman_chisq_vs_fst_null |
|:---------------|-----------:|------------------:|------------:|--------------:|------------------:|------------------------:|-----------------------:|-----------------------------:|------------------------:|--------------------------------:|---------------------:|-----------------------------------:|
| gwas_pipe_noPC |          0 |             19999 |       1.334 |             6 |                17 |                   19999 |                 1.3295 |                           11 |                      21 |                               6 |                   50 |                             0.1198 |
| gwas_pipe_PC   |         10 |             19999 |       1.011 |             2 |                 3 |                   19999 |                 1.0084 |                            0 |                       1 |                               3 |                   50 |                             0.0041 |

![QQ plot](qq.png)

## Methods

1. Ancestry PCs: `ancestry_pcs/ancestry_pcs.py`. PLINK2 QC (MAF ≥ 0.05, missingness ≤ 2%, no pooled HWE filter), LD pruning, PC-Relate-style kinship from ancestry-predicted allele frequencies (2nd-degree cutoff 0.0884), PCA on unrelated samples, projection of all samples.
2. Association: ClawBio `gwas-pipe` (PLINK2 QC + REGENIE two-step), with the PCs passed through `--covar`, run once with and once without the PCs.
3. λGC is the median association χ² over the χ² median for 1 df (0.4549).

Every underlying command is in `reproducibility/pipeline_commands.sh`; `reproducibility/commands.sh` reruns the whole skill.


---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
