#!/usr/bin/env bash
# Fizibilite testi (FX): F1/F1b, F2, F3, karar. Yaklaşık 1 saat (CPU). Kullanım: bash kill_tests/run_fx.sh
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-python}
mkdir -p logs
for t in fx_f2_power fx_f1_signal fx_f3_adversarial fx_verdict; do
  echo "===== $t ====="
  "$PY" kill_tests/$t.py 2>&1 | tee "logs/kt_$t.log"
done
