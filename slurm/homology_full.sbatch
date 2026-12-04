#!/bin/bash
#SBATCH -J pnc-homology
#SBATCH -p <bölüm>
#SBATCH -A <hesap>
#SBATCH -c 1
#SBATCH --mem=12G                 # Araport11'in tamamı (~52 bin dizi) ~3.5 GB ölçüldü; pay bırakıldı
#SBATCH -t 01:00:00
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
