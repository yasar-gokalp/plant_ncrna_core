#!/bin/bash
#SBATCH -J pnc-planted
# Bölüm (-p), hesap (-A), çekirdek (-c) ve süre (-t) burada SABİT DEĞİL: kuyruk kuralları
# kullanıcıya ve kümeye göre değişir. slurm/psubmit.sh bunları slurm/qargs.sh'a doğrulatır ve
# doğrulama kalırsa sbatch'i HİÇ çağırmaz. `sbatch $(slurm/qargs.sh ...)` yazmayın: qargs hata
# verince komut ikamesi boş kalır ve iş sessizce VARSAYILAN kuyruğa gider.
#   slurm/psubmit.sh debug slurm/validation_array.sbatch
#SBATCH -N 1
#SBATCH --mem=8G
#SBATCH --array=0-9               # 10 parça x REPS tekrar = toplam tekrar
#SBATCH -o logs/%x_%A_%a.out
# Bilerek kusur ekleme simülasyonu (v_planted) dizi işi olarak. Her parça kendi tekrar aralığını koşar;
# tohumlar mutlak tekrar numarasına bağlı olduğu için parçalı ve tek parça koşu aynı tekrarları üretir.
# Bitince birleştirme:  slurm/psubmit.sh debug slurm/validation_merge.sbatch --dependency=afterok:<dizi_iş_no>
source slurm/env.sh
REPS=${REPS:-10}
VP_BOOT=${VP_BOOT:-group} $PY kill_tests/validation/v_planted.py --reps $REPS --perm-reps 100000 --n-perm ${NPERM:-200} \
  --tag "_part${SLURM_ARRAY_TASK_ID}"
