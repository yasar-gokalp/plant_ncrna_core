#!/bin/bash
#SBATCH -J pnc-killtests
#SBATCH -p <bölüm>
#SBATCH -A <hesap>
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 06:00:00
#SBATCH -o logs/%x_%j.out
# v1 ve v2 kill test'leri (FX bloğu hariç: o ayrı ve GPU/torch ister).
# Önce slurm/ensembles.sbatch bitmiş olmalı:  sbatch --dependency=afterok:<iş_no> slurm/kill_tests.sbatch
source slurm/env.sh
bash kill_tests/run_cheap.sh
$PY kill_tests/b2_blast_homology.py
bash kill_tests/run_block_c.sh
$PY kill_tests/c1b_biotype_strata.py
KT_DESIGN=v2 bash -c 'for t in v2_criteria c1_covariates c1b_biotype_strata c2_genomic_context c3_coding_similarity \
  c5_crop_test b1_fold_overlap b2_blast_homology b3_query_positive_overlap b6_duplicates c4_permutation_null; do
  echo "===== [v2] $t ====="; "$PY" kill_tests/$t.py 2>&1 | tee "logs/kt_v2_$t.log"; done'
$PY kill_tests/iv_incremental_value.py
