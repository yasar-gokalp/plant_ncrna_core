#!/bin/bash
#SBATCH -J pnc-ensembles
# Bölüm (-p), hesap (-A), çekirdek (-c) ve süre (-t) burada SABİT DEĞİL: kuyruk kuralları
# kullanıcıya ve kümeye göre değişir. Gönderirken slurm/qargs.sh doğrulayarak verir:
#   sbatch $(slurm/qargs.sh cpu) slurm/ensembles.sbatch
#SBATCH -N 1
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.out
# Eşleştirme stabilitesi ve v1/v2 toplulukları (kill test'lerin dayandığı yayımlanan sonuçlar).
source slurm/env.sh
$PY run_matching_stability.py --draws ${DRAWS:-10}
$PY run_matching_ensemble.py --design v1
$PY run_matching_ensemble.py --design v2
cp matching_stability_results.csv matching_ensemble_results.csv matching_ensemble_v2_results.csv results/
