#!/bin/bash
#SBATCH -J pnc-planted-merge
# Bölüm (-p), hesap (-A), çekirdek (-c) ve süre (-t) burada SABİT DEĞİL: kuyruk kuralları
# kullanıcıya ve kümeye göre değişir. Gönderirken slurm/qargs.sh doğrulayarak verir:
#   sbatch $(slurm/qargs.sh debug) slurm/validation_merge.sbatch
#SBATCH --mem=2G
#SBATCH -o logs/%x_%j.out
source slurm/env.sh
$PY kill_tests/validation/v_planted.py --merge "results/validation/planted_raw_part*.csv" --tag _truba
$PY kill_tests/validation/v_context.py --reps ${CTX_REPS:-100}
