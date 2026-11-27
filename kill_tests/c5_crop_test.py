"""
C5 — Kırpma testi, kendi modelimiz (protokol: Blok C, Z).
Tüm diziler merkezden 200 nt'ye kırpılır (200 nt'den kısa olan yok; olsa olduğu gibi kalır). İki varyant:
  (a) yalnız test kırpılır (EVlncRNA-net'e uygulanan testin birebir karşılığı: eğitim tam uzunlukta),
  (b) eğitim + test kırpılır (protokol metnindeki 'tüm diziler').
Kriter (Dinük RF): her İKİ varyantta da AUROC düşüşü <= 0.10 (3 topluluk ortalaması).
(EVlncRNA-net'te varyant (a) düşüşü 0.864 -> 0.591 = 0.27 idi.)
"""
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

L = 200


def crop(s):
    if len(s) <= L:
        return s
    a = (len(s) - L) // 2
    return s[a:a + L]


cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
folds = C.published_folds(pos)
rows = []
for m, (feat, mt) in C.MODELS3.items():
    full, ta, tb = [], [], []
    for e in C.ENS_SEEDS:
        draws = C.ensemble_draws(pos, pool, e)
        o = C.cached_oof(pos, pool, m, e)
        full.append(roc_auc_score(o.y, o.s))
        oa = C.ensemble_oof(pos, draws, C.kmer_feats(feat), mt, folds, test_tf=crop)
        ob = C.ensemble_oof(pos, draws, C.kmer_feats(feat), mt, folds, train_tf=crop, test_tf=crop)
        ta.append(roc_auc_score(oa.y, oa.s))
        tb.append(roc_auc_score(ob.y, ob.s))
    rows.append({"Model": m, "tam": round(np.mean(full), 3), "(a) yalnız test kırpık": round(np.mean(ta), 3),
                 "düşüş (a)": round(np.mean(full) - np.mean(ta), 3), "(b) eğitim+test kırpık": round(np.mean(tb), 3),
                 "düşüş (b)": round(np.mean(full) - np.mean(tb), 3)})
    print(f"{m}: tam {np.mean(full):.3f} | (a) {np.mean(ta):.3f} | (b) {np.mean(tb):.3f}", flush=True)
res = pd.DataFrame(rows)
res.to_csv(os.path.join(C.RES, "c5_crop_test.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + res.to_string(index=False))
d = res[res.Model == "Dinük RF"].iloc[0]
ok = d["düşüş (a)"] <= 0.10 and d["düşüş (b)"] <= 0.10
C.record("C5 Kırpma testi", ok, f"Dinük RF {d['tam']:.3f} -> (a) {d['(a) yalnız test kırpık']:.3f} "
         f"[düşüş {d['düşüş (a)']:+.3f}], (b) {d['(b) eğitim+test kırpık']:.3f} [düşüş {d['düşüş (b)']:+.3f}]")
