#!/bin/bash
#SBATCH -J pnc-planted-merge
#SBATCH -p <bölüm>
#SBATCH -A <hesap>
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 00:15:00
#SBATCH -o logs/%x_%j.out
source slurm/env.sh
$PY kill_tests/validation/v_planted.py --merge "results/validation/planted_raw_part*.csv" --tag _truba
$PY kill_tests/validation/v_context.py --reps ${CTX_REPS:-100}
