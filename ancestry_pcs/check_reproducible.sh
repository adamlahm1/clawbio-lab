#!/usr/bin/env bash
# Run the whole analysis twice in separate folders and confirm every numeric
# output is byte-identical. If results/ancestry_pcs/checksums.sha256 is
# committed, also confirm this machine reproduces those exact numbers.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

ancestry_pcs/run_all.sh "$TMP/run1" > "$TMP/run1.log"
ancestry_pcs/run_all.sh "$TMP/run2" > "$TMP/run2.log"

if diff "$TMP/run1/checksums.sha256" "$TMP/run2/checksums.sha256"; then
  echo "PASS: two runs on this machine are identical ($(wc -l < "$TMP/run1/checksums.sha256") files)"
else
  echo "FAIL: the two runs differ (see diff above)"; exit 1
fi

if [ -f results/ancestry_pcs/checksums.sha256 ]; then
  if diff results/ancestry_pcs/checksums.sha256 "$TMP/run1/checksums.sha256"; then
    echo "PASS: matches the committed results/ancestry_pcs/checksums.sha256"
  else
    echo "FAIL: differs from the committed checksums (see diff above)"; exit 1
  fi
fi
