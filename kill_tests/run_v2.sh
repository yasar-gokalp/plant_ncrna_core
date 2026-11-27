#!/usr/bin/env bash
# v2 (bağlam×biyotip katmanlı eşleştirme) — tüm adımlar. Kullanım: bash kill_tests/run_v2.sh
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-python}
mkdir -p logs
"$PY" run_matching_ensemble.py --design v2 2>&1 | tee logs/ensemble_v2.log
cp matching_ensemble_v2_results.csv results/
export KT_DESIGN=v2
for t in v2_criteria c1_covariates c1b_biotype_strata c2_genomic_context c3_coding_similarity c5_crop_test \
         b1_fold_overlap b2_blast_homology b3_query_positive_overlap b6_duplicates c4_permutation_null; do
  echo "===== [v2] $t ====="
  "$PY" kill_tests/$t.py 2>&1 | tee "logs/kt_v2_$t.log"
done
echo; grep "^\[v2\]" results/kill_tests/summary.csv
