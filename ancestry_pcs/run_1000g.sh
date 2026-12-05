#!/usr/bin/env bash
# Real-data test: 1000 Genomes Phase 3 genotypes (chromosomes 15-22, 2,504
# people, 26 populations) with a simulated, ancestry-confounded trait.
# Computes ancestry PCs, runs the GWAS with and without them, and writes a
# checksum manifest.
#
# Usage (from the repository root, after ./setup.sh):
#   ancestry_pcs/run_1000g.sh [OUTPUT_DIR] [RAW_DIR]
#     OUTPUT_DIR default: results/ancestry_pcs_1000g
#     RAW_DIR    default: data/1000g (downloaded here if missing, about 3 GB)
#
# Needs ftp.1000genomes.ebi.ac.uk to be reachable for the first download.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${1:-results/ancestry_pcs_1000g}"
RAW="${2:-data/1000g}"
SEED="${SEED:-20261205}"
N_PCS="${N_PCS:-10}"
CHROMS="15 16 17 18 19 20 21 22"
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502

export PATH="$ROOT/tools/gwas-env/bin:$PATH"
PY="$ROOT/.venv/bin/python"
GWAS_PIPE="$("$PY" -c 'import clawbio, os; print(os.path.dirname(clawbio.__file__))')/skills/gwas-pipeline/gwas_pipeline.py"
grep -q "Columns are located by header name" "$GWAS_PIPE" && grep -q -- "--cmd-timeout" "$GWAS_PIPE" || \
  { echo "Run ./setup.sh first (ClawBio patches missing)" >&2; exit 1; }

echo "[0/3] 1000 Genomes inputs in $RAW"
mkdir -p "$RAW"
[ -f "$RAW/integrated_call_samples_v3.20130502.ALL.panel" ] || \
  curl -sSfL -o "$RAW/integrated_call_samples_v3.20130502.ALL.panel" "$BASE/integrated_call_samples_v3.20130502.ALL.panel"
for c in $CHROMS; do
  [ -f "$RAW/chr$c.vcf.gz" ] || \
    curl -sSfL -o "$RAW/chr$c.vcf.gz" "$BASE/ALL.chr$c.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
done
# The downloads must be the exact files these results were built from
(cd "$RAW" && sha256sum -c --quiet "$ROOT/ancestry_pcs/inputs_1000g.sha256")

rm -rf "$OUT"
mkdir -p "$OUT"

echo "[1/3] Real genotypes + simulated trait (seed $SEED)"
# shellcheck disable=SC2086
"$PY" "$ROOT/ancestry_pcs/prepare_1000g.py" --raw "$RAW" --out "$OUT/data" --seed "$SEED" --chroms $CHROMS

echo "[2/3] Computing ancestry PCs"
"$PY" "$ROOT/ancestry_pcs/ancestry_pcs.py" --bfile "$OUT/data/cohort" --out "$OUT/pcs" \
  --labels "$OUT/data/truth_samples.tsv" --n-pcs "$N_PCS" --prune "1000kb 1 0.1" --threads 1 --seed 1

echo "[3/3] GWAS with and without PCs"
"$PY" "$ROOT/ancestry_pcs/compare.py" --sim "$OUT/data" --pcs "$OUT/pcs" --out "$OUT/compare" \
  --n-pcs "$N_PCS" --gwas-pipeline "$GWAS_PIPE" --threads 1 \
  --gwas-args "--step1-bsize 1000 --cmd-timeout 3600"   # REGENIE-recommended step-1 block size (100 runs out of memory); step 1 takes ~12 min, over the default 10-min limit

{
  echo "clawbio $("$PY" -c 'import importlib.metadata as m; print(m.version("clawbio"))')"
  plink2 --version
  echo "regenie $(regenie --version 2>&1 | head -1)"
  "$PY" --version
} > "$OUT/versions.txt"

(
  cd "$OUT"
  printf '%s\n' data/cohort.bed data/cohort.bim data/cohort.fam data/pheno.txt data/truth_samples.tsv \
    data/truth_snps.tsv pcs/pcs_covar.txt pcs/eigenval.tsv pcs/related_removed.txt compare/comparison.tsv
  find compare -name 'glm.Y.glm.linear' -o -name 'gwas_results.tsv'
) | sort | (cd "$OUT" && xargs sha256sum) > "$OUT/checksums.sha256"

echo
cat "$OUT/compare/comparison.md"
