#!/usr/bin/env bash
# A2 — Yeni ortam (protokol: Blok A). requirements.lock'tan sıfır venv kurar, temiz klonda stabilite ve
# topluluk betiklerini koşturur, masaüstü repodaki results/ ile karşılaştırır. Kriter: maks. fark = 0.
# Kullanım:  bash kill_tests/a2_fresh_env.sh [/data/repro] [~/Desktop/plant_ncrna_core]
set -euo pipefail
REPRO=${1:-/data/repro}
REF=${2:-$HOME/Desktop/plant_ncrna_core}
cd "$REPRO"
git fetch -q --tags origin && git checkout -q v0.2.3
echo "Python: $(python3 --version)  (requirements.lock bir cp312 ortamından alındı)"
rm -rf .venv_a2
python3 -m venv .venv_a2
.venv_a2/bin/pip install -q --upgrade pip
.venv_a2/bin/pip install -q -r requirements.lock --extra-index-url https://download.pytorch.org/whl/cpu
P=.venv_a2/bin/python
mkdir -p a2_out
$P run_matching_stability.py 2>&1 | tee a2_out/stability.log
$P run_matching_ensemble.py  2>&1 | tee a2_out/ensemble.log
$P - "$REF" <<'PYEOF'
import sys, pandas as pd
ref = sys.argv[1]
ok = True
for f in ["matching_ensemble_results.csv", "matching_stability_results.csv"]:
    old = pd.read_csv(f"{ref}/results/{f}", header=[0, 1], index_col=0)
    new = pd.read_csv(f, header=[0, 1], index_col=0)
    c = old.columns.intersection(new.columns)
    d = (old[c].astype(float) - new[c].astype(float)).abs().max().max()
    ok &= d == 0
    print(f"{f}: maksimum fark = {d:.3g} -> {'AYNI' if d == 0 else 'FARKLI!'}")
print(f"\n### A2 Yeni ortam: {'GEÇTİ' if ok else 'KALDI'}")
PYEOF
