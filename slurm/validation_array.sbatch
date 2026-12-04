#!/bin/bash
#SBATCH -J pnc-planted
#SBATCH -p <bölüm>
#SBATCH -A <hesap>
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH --array=0-9               # 10 parça x REPS tekrar = toplam tekrar
#SBATCH -o logs/%x_%A_%a.out
# Bilerek kusur ekleme simülasyonu (v_planted) dizi işi olarak. Her parça kendi tekrar aralığını koşar;
# tohumlar mutlak tekrar numarasına bağlı olduğu için parçalı ve tek parça koşu aynı tekrarları üretir.
# Bitince birleştirme:  sbatch --dependency=afterok:<dizi_iş_no> slurm/validation_merge.sbatch
source slurm/env.sh
REPS=${REPS:-10}
VP_BOOT=${VP_BOOT:-group} $PY kill_tests/validation/v_planted.py --reps $REPS --perm-reps 100000 --n-perm ${NPERM:-200} \
  --tag "_part${SLURM_ARRAY_TASK_ID}"
