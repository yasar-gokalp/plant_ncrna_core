#!/usr/bin/env bash
# Protokol sırası 3–8: A4, A5, A6, B1, B3, B6 (A2 ayrı: a2_fresh_env.sh)
# Kullanım (repo kökünden):  bash kill_tests/run_cheap.sh
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-python}
mkdir -p logs
for t in a6_feature_check a4_edge_inputs b6_duplicates b1_fold_overlap b3_query_positive_overlap a5_score_invariance; do
  echo "===== $t ====="
  "$PY" kill_tests/$t.py 2>&1 | tee "logs/kt_$t.log"
done
echo
echo "===== ÖZET (results/kill_tests/summary.csv) ====="
cat results/kill_tests/summary.csv
