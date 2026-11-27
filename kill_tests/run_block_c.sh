#!/usr/bin/env bash
# Protokol sırası 10–14: C1, C2, C3, C5, C4 (C4 en uzunu, en sona).  Kullanım: bash kill_tests/run_block_c.sh
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-python}
mkdir -p logs
for t in c1_covariates c2_genomic_context c3_coding_similarity c5_crop_test c4_permutation_null; do
  echo "===== $t ====="
  "$PY" kill_tests/$t.py 2>&1 | tee "logs/kt_$t.log"
done
echo; tail -n 6 results/kill_tests/summary.csv
