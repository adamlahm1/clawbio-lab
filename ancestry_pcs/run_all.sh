#!/usr/bin/env bash
# End-to-end: simulate a structured cohort, compute ancestry PCs, run the GWAS
# with and without them, and write a checksum manifest of the results.
#
# Usage (from the repository root, after ./setup.sh):
#   ancestry_pcs/run_all.sh [OUTPUT_DIR]        default: results/ancestry_pcs
#
# Everything is seeded and PLINK2 runs single-threaded, so two runs give
# identical numbers; ancestry_pcs/check_reproducible.sh verifies that.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${1:-results/ancestry_pcs}"
SEED="${SEED:-20261205}"
N_PCS="${N_PCS:-10}"

export PATH="$ROOT/tools/gwas-env/bin:$PATH"
PY="$ROOT/.venv/bin/python"
CLAWBIO_DIR="$("$PY" -c 'import clawbio, os; print(os.path.dirname(clawbio.__file__))')"
GWAS_PIPE="$CLAWBIO_DIR/skills/gwas-pipeline/gwas_pipeline.py"

# Fail early if ClawBio's REGENIE parser fix is missing (see patches/)
if ! grep -q "Columns are located by header name" "$GWAS_PIPE"; then
  echo "ClawBio gwas-pipe is unpatched: run ./setup.sh (it applies patches/*.patch)" >&2
  exit 1
fi

rm -rf "$OUT"
mkdir -p "$OUT"

echo "[1/3] Simulating cohort (seed $SEED)"
"$PY" "$ROOT/ancestry_pcs/simulate.py" --out "$OUT/sim" --seed "$SEED"

echo "[2/3] Computing ancestry PCs"
"$PY" "$ROOT/ancestry_pcs/ancestry_pcs.py" --bfile "$OUT/sim/cohort" --out "$OUT/pcs" \
  --labels "$OUT/sim/truth_samples.tsv" --n-pcs "$N_PCS" --threads 1 --seed 1

echo "[3/3] GWAS with and without PCs"
"$PY" "$ROOT/ancestry_pcs/compare.py" --sim "$OUT/sim" --pcs "$OUT/pcs" --out "$OUT/compare" \
  --n-pcs "$N_PCS" --gwas-pipeline "$GWAS_PIPE" --threads 1

# Versions and checksums. Numeric outputs only; logs and figures embed
# timestamps or paths and are excluded on purpose.
{
  echo "clawbio $("$PY" -c 'import importlib.metadata as m; print(m.version("clawbio"))')"
  plink2 --version
  echo "regenie $(regenie --version 2>&1 | head -1)"
  "$PY" --version
} > "$OUT/versions.txt"

(
  cd "$OUT"
  find sim -name 'cohort.bed' -o -name 'cohort.bim' -o -name 'cohort.fam' -o -name 'pheno.txt' -o -name 'truth_*.tsv'
  echo pcs/pcs_covar.txt
  echo pcs/eigenval.tsv
  echo pcs/related_removed.txt
  echo compare/comparison.tsv
  find compare -name 'glm.Y.glm.linear' -o -name 'gwas_results.tsv'
) | sort | (cd "$OUT" && xargs sha256sum) > "$OUT/checksums.sha256"

echo
cat "$OUT/compare/comparison.md"
echo
echo "Checksums: $OUT/checksums.sha256"
