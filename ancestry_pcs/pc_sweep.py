#!/usr/bin/env python3
"""Sweep ancestry covariate counts using the existing PLINK2 GWAS and scoring code.

Example: python ancestry_pcs/pc_sweep.py --sim ancestry_pcs/example_data
    --pcs results/ancestry_pcs/pcs --out work/pc_sweep_sim
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from compare import covar_subset, plink_glm, score, null_mask


def summarize(results: dict[int, pd.DataFrame], truth: pd.DataFrame) -> pd.DataFrame:
    """Score identical, successfully tested variants with one Bonferroni denominator."""
    if not results or truth['ID'].duplicated().any():
        raise ValueError('Need at least one run and unique truth variant IDs')
    clean = {}
    common = set(truth['ID'])
    for k, df in results.items():
        if df['ID'].duplicated().any():
            raise ValueError(f'Duplicate variant IDs at k={k}')
        valid = np.isfinite(df['CHISQ']) & np.isfinite(df['P']) & df['P'].between(0, 1)
        clean[k] = df.loc[valid]
        common &= set(clean[k]['ID'])
    matched = truth[truth['ID'].isin(common)]
    if not common or not null_mask(matched).any():
        raise ValueError('No common successfully tested null variants')
    return pd.DataFrame([{'k': k, **score(clean[k], matched, len(common))}
                         for k in sorted(clean)])


def write_outputs(table: pd.DataFrame, out: Path) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / 'pc_sweep.tsv', sep='\t', index=False)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(table['k'], table['lambda_gc_null'], marker='o', label='Null variants')
    ax.axhline(1, linestyle='--', color='grey', label='Expected under null')
    ax.set(xlabel='Number of ancestry PCs', ylabel='Genomic inflation (λGC)',
           title='Ancestry covariate sensitivity')
    ax.set_xticks(table['k']); ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(out / 'pc_sweep.png', dpi=150); plt.close(fig)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sim', type=Path, required=True)
    p.add_argument('--pcs', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--ks', type=int, nargs='+', default=list(range(11)))
    p.add_argument('--threads', type=int, default=1)
    a = p.parse_args()
    ks = sorted(set(a.ks))
    if min(ks) < 0 or max(ks) > 10 or a.threads < 1:
        p.error('PC counts must be in 0..10 and threads must be positive')
    sim, pcs, out = a.sim.resolve(), a.pcs.resolve(), a.out.resolve()
    for name in ('cohort.bed', 'cohort.bim', 'cohort.fam', 'pheno.txt', 'truth_snps.tsv'):
        if not (sim / name).is_file():
            p.error(f'Missing {sim / name}')
    header = pd.read_csv(pcs / 'pcs_covar.txt', sep=r'\s+', nrows=0)
    if not {'FID', 'IID', *(f'PC{i}' for i in range(1, max(ks)+1))}.issubset(header.columns):
        p.error('PC covariate file is missing required columns')
    if out.exists() and any(out.iterdir()):
        p.error('Use a new or empty output directory; existing results are never overwritten')
    out.mkdir(parents=True, exist_ok=True)
    log, results = [], {}
    for k in ks:
        covar = covar_subset(pcs, k, out / f'covar_PC1-{k}.txt') if k else None
        results[k] = plink_glm(sim, out / f'glm_k{k}', covar, a.threads, log)
        (out / 'commands.sh').write_text('#!/usr/bin/env bash\nset -euo pipefail\n' + '\n'.join(log) + '\n')
    table = summarize(results, pd.read_csv(sim / 'truth_snps.tsv', sep='\t'))
    write_outputs(table, out)
    print(table.to_string(index=False))


if __name__ == '__main__':
    main()
