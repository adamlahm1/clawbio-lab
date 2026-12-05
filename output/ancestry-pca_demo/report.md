# Ancestry Decomposition PCA

**Date**: 2026-12-05 07:39 UTC
**Skill**: claw-ancestry-pca
**Version**: 
**Samples**: 50
**Populations**: 5
**Variants analysed**: 500
**Components computed**: 10
**Input files**:
- `demo_populations.vcf`: `f847bb32a384508cd062bda6caac0979297dbef3fe14d7e645c2b21f1f9f7c68`
- `demo_population_map.csv`: `38e694611ada17aa7d4d48013b7e35e3eec294a80192dff5455514a665080152`

---
## Variance Explained

| Component | Variance | Cumulative |
|-----------|----------|------------|
| PC1 | 7.61% | 7.61% |
| PC2 | 4.87% | 12.48% |
| PC3 | 3.82% | 16.30% |
| PC4 | 3.70% | 20.00% |
| PC5 | 3.00% | 23.00% |
| PC6 | 2.97% | 25.97% |
| PC7 | 2.80% | 28.77% |
| PC8 | 2.78% | 31.56% |
| PC9 | 2.62% | 34.17% |
| PC10 | 2.59% | 36.76% |

## Population Composition

| Population | Count | Proportion |
|------------|-------|------------|
| AFR | 8 | 16.0% |
| AMR | 5 | 10.0% |
| EAS | 7 | 14.0% |
| EUR | 22 | 44.0% |
| SAS | 8 | 16.0% |

## PCA Plots

![PCA Composite](figures/pca_composite.png)

**Panel A** (PC1 vs PC2): Main axis of population structure.
**Panel B** (PC2 vs PC3): Finer population differentiation.
**Panel C** (PC1 vs PC3): Third axis of variation.
**Panel D** (Scree plot): Variance explained per component.

## Interpretation

- **PC1** typically captures the largest axis of global differentiation
- **PC2** separates major continental groups
- **PC3** often reveals finer substructure within continental groups
- Examine the scree plot to assess how many PCs carry meaningful signal

## Methods

- **Tool**: ClawBio Ancestry PCA v0.1.0
- **PCA**: scikit-learn PCA on mean-imputed genotype matrix (0/1/2 encoding)
- **Missing data**: Per-variant mean imputation
- **Input format**: VCF with biallelic SNPs

## References

- Mallick, S. et al. (2016). The Simons Genome Diversity Project. Nature, 538, 201-206.
- Corpas, M. (2026). ClawBio. https://github.com/ClawBio/ClawBio

## Reproducibility

```bash
python skills/claw-ancestry-pca/ancestry_pca.py \
    --input demo_populations.vcf --pop-map demo_population_map.csv --output ancestry-pca_demo
```

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
