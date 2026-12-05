Variants tested in every run: 2294799; Bonferroni threshold 0.05/2294799 = 2.18e-08; PCs used: PC1-PC10

| run          |   variants_scored |   lambda_gc_null |   false_pos_bonferroni |   false_pos_p1e-5 |   causal_found_bonferroni |   causal_total |   spearman_chisq_vs_fst_null |
|:-------------|------------------:|-----------------:|-----------------------:|------------------:|--------------------------:|---------------:|-----------------------------:|
| glm_noPC     |           2294799 |          56.6341 |                 659746 |            869296 |                        48 |            100 |                       0.7153 |
| glm_PC       |           2294799 |           0.9908 |                      0 |                 2 |                         5 |            100 |                      -0.0049 |
| regenie_noPC |           2294799 |           2.1859 |                   3368 |             23479 |                         7 |            100 |                       0.2281 |
| regenie_PC   |           2294799 |           0.9525 |                      0 |                 2 |                         3 |            100 |                      -0.0086 |
