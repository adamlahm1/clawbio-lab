Variants tested in every run: 19999; Bonferroni threshold 0.05/19999 = 2.50e-06; PCs used: PC1-PC10

| run          |   variants_scored |   lambda_gc_null |   false_pos_bonferroni |   false_pos_p1e-5 |   causal_found_bonferroni |   causal_total |   spearman_chisq_vs_fst_null |
|:-------------|------------------:|-----------------:|-----------------------:|------------------:|--------------------------:|---------------:|-----------------------------:|
| glm_noPC     |             19999 |          18.5371 |                   5618 |              6211 |                        17 |             50 |                       0.6658 |
| glm_PC       |             19999 |           1.0331 |                      0 |                 0 |                         4 |             50 |                      -0.0002 |
| regenie_noPC |             19999 |           1.3295 |                     11 |                21 |                         6 |             50 |                       0.1198 |
| regenie_PC   |             19999 |           1.0127 |                      0 |                 1 |                         3 |             50 |                       0.0042 |
