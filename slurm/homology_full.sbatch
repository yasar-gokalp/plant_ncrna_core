#!/bin/bash
#SBATCH -J pnc-homology
# Bölüm (-p), hesap (-A), çekirdek (-c) ve süre (-t) burada SABİT DEĞİL: kuyruk kuralları
# kullanıcıya ve kümeye göre değişir. slurm/psubmit.sh bunları slurm/qargs.sh'a doğrulatır ve
# doğrulama kalırsa sbatch'i HİÇ çağırmaz. `sbatch $(slurm/qargs.sh ...)` yazmayın: qargs hata
# verince komut ikamesi boş kalır ve iş sessizce VARSAYILAN kuyruğa gider.
#   slurm/psubmit.sh debug slurm/homology_full.sbatch
#SBATCH --mem=12G                 # Araport11'in tamamı (~52 bin dizi) ~3.5 GB ölçüldü; pay bırakıldı
#SBATCH -o logs/%x_%j.out
# Tüm Araport11 transkriptlerinde homoloji grupları (büyük havuz kurulumunun ön adımı ve hız testi).
source slurm/env.sh
$PY - <<'PY'
import time, numpy as np, pandas as pd
import rematch_set_B_clean as RM
from utils import load_fasta, homology_groups
tx = load_fasta(RM.FASTA_PATH)
ids = [k for k, v in tx.items() if len(v) >= 200]
t = time.time()
g = homology_groups([tx[k] for k in ids])
pd.DataFrame({"id": ids, "homology_group": g}).to_csv("results/araport11_homology_groups.csv", index=False)
print(f"{len(ids)} dizi, {g.max() + 1} grup, {time.time() - t:.0f} sn")
PY
