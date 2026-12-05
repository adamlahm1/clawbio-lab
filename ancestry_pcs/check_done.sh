#!/usr/bin/env bash
# Definition of done, in one command (see PROJECT.md).
# Runs the analysis twice and checks it reproduces the committed numbers
# (criterion 6), then checks criteria 1-5 and 7 on the committed results.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
echo "== Criterion 6: reproducibility"
ancestry_pcs/check_reproducible.sh
echo
echo "== Criteria 1-5, 7"
.venv/bin/python ancestry_pcs/check_done.py results/ancestry_pcs
