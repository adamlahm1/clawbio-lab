#!/usr/bin/env bash
# GWAS Pipeline — reproducibility log
# Generated: 2026-12-05 10:02:14 UTC

/home/user/clawbio-lab/tools/gwas-env/bin/plink2 --bfile /home/user/clawbio-lab/results/ancestry_pcs_1000g/data/cohort --geno 0.02 --mind 0.02 --maf 0.01 --hwe 1e-06 --make-bed --out /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/qc/qc_filtered
/home/user/clawbio-lab/tools/gwas-env/bin/plink2 --bfile /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/qc/qc_filtered --indep-pairwise 1000 100 0.9 --out /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/qc/ld_prune
/home/user/clawbio-lab/tools/gwas-env/bin/regenie --step 1 --bed /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/qc/qc_filtered --phenoFile /home/user/clawbio-lab/results/ancestry_pcs_1000g/data/pheno.txt --phenoCol Y --bsize 1000 --out /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/step1/fit_out --extract /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/qc/ld_prune.prune.in
/home/user/clawbio-lab/tools/gwas-env/bin/regenie --step 2 --phenoFile /home/user/clawbio-lab/results/ancestry_pcs_1000g/data/pheno.txt --phenoCol Y --pred /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/step1/fit_out_pred.list --bsize 200 --out /home/user/clawbio-lab/results/ancestry_pcs_1000g/compare/regenie_noPC/step2/assoc_out --bed /home/user/clawbio-lab/results/ancestry_pcs_1000g/data/cohort
