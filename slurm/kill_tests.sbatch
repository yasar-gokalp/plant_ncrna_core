#!/bin/bash
#SBATCH -J pnc-killtests
#SBATCH -N 1
#SBATCH --mem=16G
#SBATCH -o logs/%x_%j.out
# Bölüm (-p), hesap (-A), çekirdek (-c) ve süre (-t) burada SABİT DEĞİL: kuyruk kuralları
# kullanıcıya ve kümeye göre değişir. slurm/psubmit.sh bunları slurm/qargs.sh'a doğrulatır ve
# doğrulama kalırsa sbatch'i HİÇ çağırmaz. `sbatch $(slurm/qargs.sh ...)` yazmayın: qargs hata
# verince komut ikamesi boş kalır ve iş sessizce VARSAYILAN kuyruğa gider.
#   slurm/psubmit.sh cpu slurm/kill_tests.sbatch
# NOT: eski başlıktaki -c 8 / -t 06:00:00 hiçbir ARF kuyruğuna uymuyordu (debug 4 saatle,
# barbun/hamsi/orfoz 20/28/56 çekirdek alt sınırıyla reddeder). Bu yüzden kaldırıldı.
#
# v1 ve v2 kill test'leri (FX bloğu hariç: o ayrı ve GPU/torch ister).
# Önce slurm/ensembles.sbatch bitmiş olmalı:
#   slurm/psubmit.sh cpu slurm/kill_tests.sbatch --dependency=afterok:<iş_no>
source slurm/env.sh

fail=0
# Her adımı çalıştırır, çıkış kodunu KAYBETMEDEN loglar. Eski sürümde `| tee` yüzünden
# python'un çıkış kodu tee'ninkiyle değişiyor ve başarısız testler sessizce atlanıyordu.
run_step() {                     # run_step <etiket> <komut...>
  local tag=$1; shift
  echo "═════ $tag ═════"
  set +e
  "$@" > >(tee "logs/kt_${tag}.log") 2>&1
  local rc=${PIPESTATUS[0]}
  set -e
  if [ "$rc" -ne 0 ]; then
    echo "!!!! $tag BAŞARISIZ (çıkış kodu $rc) — logs/kt_${tag}.log" >&2
    fail=$((fail + 1))
  fi
  return 0
}

run_step cheap        bash kill_tests/run_cheap.sh
run_step b2_blast     $PY kill_tests/b2_blast_homology.py
run_step block_c      bash kill_tests/run_block_c.sh
run_step c1b_biotype  $PY kill_tests/c1b_biotype_strata.py

export KT_DESIGN=v2
for t in v2_criteria c1_covariates c1b_biotype_strata c2_genomic_context c3_coding_similarity \
         c5_crop_test b1_fold_overlap b2_blast_homology b3_query_positive_overlap b6_duplicates \
         c4_permutation_null; do
  run_step "v2_$t" $PY "kill_tests/$t.py"
done
unset KT_DESIGN

run_step iv  $PY kill_tests/iv_incremental_value.py

echo
if [ "$fail" -gt 0 ]; then
  echo "SONUÇ: $fail adım BAŞARISIZ. Sonuçlar eksik; summary.csv'yi geçerli sayma." >&2
  exit 1
fi
echo "SONUÇ: tüm adımlar koştu (geçti/kaldı kararları için results/kill_tests/summary.csv)."
