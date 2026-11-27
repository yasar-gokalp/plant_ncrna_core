"""
C4 — Topluluk permütasyon null (protokol: Blok C, Z).
Etiketler gen-grup (eşleşmiş çift) içinde karıştırılır: her permütasyonda her pozitif indeks için yazı-tura;
'tura' gelen çiftlerde pozitif ile o pozitife eşlenmiş negatif(ler)in etiketi her çekilişte yer değiştirir.
Sonra yayımlanan topluluk hattının tamamı (E0, 10 çekiliş, yayımlanan fold'lar, Dinük RF) çalıştırılır.
Kriter: gözlenen AUROC (yayımlanan E0) null dağılımının %99'unun üstünde (p < 0.01) VE null ortalaması
0.50 ± 0.03. Varsayılan 100 permütasyon (--n).
"""
import argparse
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=100)
a = ap.parse_args()
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
obs_o = C.validate_core(pos, pool)
obs = roc_auc_score(obs_o.y, obs_o.s)
draws = C.ensemble_draws(pos, pool, 0)
folds = C.published_folds(pos)
fx = C.kmer_feats("Dinük(16)")
null = []
for p in range(a.n):
    flip = np.random.default_rng(10_000 + p).random(len(pos)) < 0.5
    o = C.ensemble_oof(pos, draws, fx, "RF", folds, label_flip=flip)
    null.append(roc_auc_score(o.y, o.s))
    if (p + 1) % 10 == 0:
        print(f"  {p + 1}/{a.n} permütasyon | null ort {np.mean(null):.3f}", flush=True)
null = np.array(null)
pval = (1 + (null >= obs).sum()) / (1 + len(null))
q99 = np.percentile(null, 99)
pd.DataFrame({"null_auroc": null}).to_csv(os.path.join(C.RES, "c4_permutation_null.csv"), index=False)
print(f"\nGözlenen {obs:.3f} | null ort {null.mean():.3f} ± {null.std():.3f} | %99 {q99:.3f} | maks {null.max():.3f} | p = {pval:.3g}")
ok = obs > q99 and abs(null.mean() - 0.5) <= 0.03
C.record("C4 Permütasyon null", ok,
         f"gözlenen {obs:.3f} vs null {null.mean():.3f}±{null.std():.3f} (%99 {q99:.3f}, n={len(null)}), p={pval:.2g}")
