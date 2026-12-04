#!/bin/bash
#SBATCH -J pnc-ensembles
#SBATCH -p <bölüm>                # `sinfo` ile listeleyin
#SBATCH -A <hesap>                # TRUBA proje/hesap adınız
#SBATCH -N 1
#SBATCH -c 8                      # topluluk/çekiliş başına bir iş; 3 topluluk için 3-8 yeterli
#SBATCH --mem=16G
#SBATCH -t 04:00:00
#SBATCH -o logs/%x_%j.out
# Eşleştirme stabilitesi ve v1/v2 toplulukları (kill test'lerin dayandığı yayımlanan sonuçlar).
source slurm/env.sh
$PY run_matching_stability.py --draws ${DRAWS:-10}
$PY run_matching_ensemble.py --design v1
$PY run_matching_ensemble.py --design v2
cp matching_stability_results.csv matching_ensemble_results.csv matching_ensemble_v2_results.csv results/
