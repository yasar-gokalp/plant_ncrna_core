"""A3 #3 — README/CLAIMS'teki "N1'de EVlncRNA-net vs Dinük RF: Δ −0,009 [−0,068, +0,051]" sayısının kaynağı
kayıp (N1 OOF'u sonraki N2a koşusunda üzerine yazıldı). Bu betik yeniden üretir:
  1) EVlncRNA-net'i N1'de (Set B, 84 çift) yayımlanan tasarımla eğitir: grup = utils.merged_groups (eşleşmiş
     çiftler + paylaşılan kontroller + homologlar aynı fold'da; B1 sonrası 74 grup), StratifiedGroupKFold(5, 42),
     retrain_negative_definition_evlncrnanet.run_condition (aynı mimari, epoch, tohum).
  2) Dinük RF'yi (yayımlanan model) EVlncRNA-net'in BİREBİR AYNI fold'larıyla eğitir.
  3) Δ = AUROC(EVlncRNA-net) − AUROC(Dinük RF), 2000 bootstrap: sınıf-tabakalı ve birleşik grup (küme).
Not: eski sayı B1 öncesi 75 grupla hesaplanmıştı; yeni sayının farklı çıkması beklenir.
Kullanım (plant_ncrna_core kökünden, EVlncRNA-net venv'iyle):
  OMP_NUM_THREADS=4 nohup nice -n 19 ~/Desktop/EVlncRNA_net/EVLncRNA-net/venv/bin/python kill_tests/audit/run_n1_paired.py \
      > results/audit/n1_evlncrnanet/run.log 2>&1 &"""
import datetime
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EV = Path.home() / "Desktop/EVlncRNA_net/EVLncRNA-net"
os.chdir(EV)                                   # EVlncRNA-net modülleri göreli yol kullanıyor
sys.path[:0] = [str(EV), str(ROOT)]

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

import retrain_negative_definition_evlncrnanet as RND  # noqa: E402
import run_cross_benchmark_rf_svm as R  # noqa: E402
from utils import load_fasta, merged_groups  # noqa: E402

OUT = ROOT / "results" / "audit" / "n1_evlncrnanet"
OUT.mkdir(parents=True, exist_ok=True)
RND.CKPT_ROOT = str(OUT / "checkpoints")       # run_condition bunu çağrı anında okur
desc = subprocess.run(["git", "-C", str(ROOT), "describe", "--always", "--dirty"], capture_output=True, text=True)
print(f"[başlık] {datetime.datetime.now().isoformat(timespec='seconds')} | repo {desc.stdout.strip()} | "
      f"PYTHONHASHSEED={os.environ.get('PYTHONHASHSEED', 'ayarsız')} | threads {RND.N_THREADS}", flush=True)

cohort = pd.read_csv(ROOT / "data/raw/strictly_matched_cohort.csv")
seqs = {k: v.upper().replace("U", "T") for k, v in load_fasta(str(ROOT / "data/raw/cohort_84_pairs.fa")).items()}
cohort["seq"] = cohort.id.map(seqs)
assert cohort.seq.notna().all()
n = len(cohort) // 2
assert (cohort.label.values[:n] == 1).all() and (cohort.label.values[n:] == 0).all(), "çift sırası beklenmiyor"
groups = np.asarray(merged_groups(cohort, n_pairs=n))
print(f"N1: {len(cohort)} satır, {cohort.id.nunique()} benzersiz id, {len(np.unique(groups))} birleşik grup "
      f"(yayımlanan: 74)", flush=True)
y = cohort.label.values.astype(int)

torch.set_num_threads(RND.N_THREADS)
oof, summary = RND.run_condition("N1", "4 kovaryatta eşleştirilmiş Araport11 ncRNA", list(cohort.id),
                                 list(cohort.seq), y, groups, torch.device("cpu"))
oof.to_csv(OUT / "n1_evlncrnanet_oof.csv", index=False)
print("\nEVlncRNA-net N1 özeti:", summary, flush=True)

# Dinük RF, aynı fold'lar
fold = oof.fold.values
X = np.asarray(R.features(cohort)["Dinük(16)"])
rf = np.zeros(len(y))
for k in sorted(set(fold)):
    tr, te = fold != k, fold == k
    rf[te] = R.score(R.make_model("RF").fit(X[tr], y[tr]), X[te])
ev = oof.prob.values
pd.DataFrame({"id": cohort.id, "label": y, "group": groups, "fold": fold, "evnet": ev, "dinuc_rf": rf}).to_csv(
    OUT / "n1_oof_evnet_dinucrf.csv", index=False)

d0 = roc_auc_score(y, ev) - roc_auc_score(y, rf)
pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
ug = np.unique(groups)
mem = {u: np.where(groups == u)[0] for u in ug}
res = []
for name, draw in [("sınıf-tabakalı", lambda r: np.concatenate([r.choice(pos, len(pos)), r.choice(neg, len(neg))])),
                   ("birleşik grup", lambda r: np.concatenate([mem[u] for u in r.choice(ug, len(ug))]))]:
    rng, v = np.random.default_rng(42), []
    for _ in range(2000):
        i = draw(rng)
        if len(set(y[i])) == 2:
            v.append(roc_auc_score(y[i], ev[i]) - roc_auc_score(y[i], rf[i]))
    lo, hi = np.percentile(v, [2.5, 97.5])
    res.append({"şema": name, "AUROC EVlncRNA-net": roc_auc_score(y, ev), "AUROC Dinük RF": roc_auc_score(y, rf),
                "Δ": d0, "GA alt": lo, "GA üst": hi})
T = pd.DataFrame(res)
T.to_csv(OUT / "n1_delta.csv", index=False)
print("\n" + T.round(4).to_string(index=False))
print("Belgedeki (B1 öncesi, 75 grup): Δ −0,009 [−0,068, +0,051]")
