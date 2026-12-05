#!/usr/bin/env bash
# Run from the output directory
set -euo pipefail
plink2 --bfile /home/user/clawbio-lab/results/ancestry_pcs/sim/cohort --maf 0.05 --geno 0.02 --mind 0.02 --make-bed --out logs/qc --threads 1 --seed 1
plink2 --bfile logs/qc --hardy --out logs/hwe --threads 1 --seed 1
plink2 --bfile logs/qc --indep-pairwise 50 5 0.1 --out logs/prune --threads 1 --seed 1
plink2 --bfile logs/qc --extract logs/prune.prune.in --king-cutoff 0.0884 --out logs/king --threads 1 --seed 1
plink2 --bfile logs/qc --extract logs/prune.prune.in --keep logs/king.king.cutoff.in.id --freq counts --pca 10 allele-wts --out logs/pca --threads 1 --seed 1
plink2 --bfile logs/qc --extract logs/prune.prune.in --read-freq logs/pca.acount --score logs/pca.eigenvec.allele 2 6 header-read no-mean-imputation variance-standardize --score-col-nums 7-16 --out logs/proj --threads 1 --seed 1
