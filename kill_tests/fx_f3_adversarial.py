"""
FX-F3 Adversarial pilot (tanımlayıcı; karar kuralını değiştirmez).
GRL'li CNN: rakip başlık eğitim setinde standartlaştırılmış [log10 uzunluk, GC, biyotip ncRNA, intergenik]
hedeflerini tahmin eder; λ ∈ {0, 0.3, 1}. Raporlanan:
  (1) Δ = AUROC(karıştırıcılar + S_adv) − AUROC(karıştırıcılar) (F1 ile aynı istifleme, E0)
  (2) Sonradan eğitilen probe: dış eğitim gömmelerinden karıştırıcıları tahmin eden ridge/lojistik model, test
      gömmelerinde R² (log-uzunluk, GC) ve AUROC (biyotip, intergenik). λ arttıkça düşmesi beklenir; düşmüyorsa
      adversarial silme pratikte çalışmıyor demektir (Elazar & Goldberg 2018).
Kullanım: python kill_tests/fx_f3_adversarial.py [--epochs 60 --seeds 2]
"""
import argparse
import os

import _common as C
import fx_common as FX
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import r2_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ap = argparse.ArgumentParser()
ap.add_argument("--epochs", type=int, default=60)
ap.add_argument("--seeds", type=int, default=2)
a = ap.parse_args()

pos, ens, conf, seqs = FX.load_items()
folds = C.published_folds(pos)
TGT = pd.DataFrame({"log_len": np.log10(conf.length), "gc": conf.gc, "bio": conf.bio_ncRNA,
                    "intergenik": conf.ctx_intergenik})
seq2id = {s: t for t, s in seqs.items()}


class AdvCNN(FX.CNN):
    def fit_predict(self, tr_seqs, ytr, te_seqs, seed=0, return_embed=False):
        T = TGT.loc[[seq2id[s] for s in tr_seqs]].values
        T = (T - T.mean(0)) / np.where(T.std(0) < 1e-9, 1, T.std(0))
        return super().fit_predict(tr_seqs, ytr, te_seqs, seed=seed, adv_tr=T.astype(np.float32),
                                   return_embed=return_embed)


rows = []
for lam in (0.0, 0.3, 1.0):
    m = AdvCNN(epochs=a.epochs, seeds=tuple(range(a.seeds)), adv_lambda=lam)
    r = FX.run_stack(pos, ens[0], folds, conf, seqs, m, seed=0)
    d, lo, hi = FX.paired_delta(r)
    # probe
    probe = {"log_len": [], "gc": [], "bio": [], "intergenik": []}
    for tr_ids, ytr, te_ids, yte in FX.fold_sets(pos, ens[0], folds):
        _, Etr, Ete = m.fit_predict([seqs[t] for t in tr_ids], ytr, [seqs[t] for t in te_ids], seed=7,
                                    return_embed=True)
        Etr, Ete = Etr[0], Ete[0]
        for c in ("log_len", "gc"):
            pr = make_pipeline(StandardScaler(), Ridge(1.0)).fit(Etr, TGT.loc[tr_ids, c])
            probe[c].append(r2_score(TGT.loc[te_ids, c], pr.predict(Ete)))
        for c in ("bio", "intergenik"):
            yt, ye = TGT.loc[tr_ids, c].values, TGT.loc[te_ids, c].values
            if len(set(yt)) < 2 or len(set(ye)) < 2:
                continue
            pr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000)).fit(Etr, yt)
            probe[c].append(roc_auc_score(ye, pr.predict_proba(Ete)[:, 1]))
    row = {"λ": lam, "S tek başına AUROC": round(roc_auc_score(r.y, r.S), 4), "Δ": round(d, 4),
           "alt": round(lo, 4), "üst": round(hi, 4)}
    row.update({f"probe {k}": round(float(np.mean(v)), 3) if v else np.nan for k, v in probe.items()})
    rows.append(row)
    print(row, flush=True)
T = pd.DataFrame(rows)
T.to_csv(os.path.join(C.RES, "fx_f3_adversarial.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + T.to_string(index=False))
C.record("FX-F3 Adversarial pilot (tanımlayıcı — geç/kal kararı yok)", True,
         " | ".join(f"λ={r['λ']}: Δ {r['Δ']:+.3f}, probe log_len R² {r['probe log_len']}, GC R² {r['probe gc']}, "
                    f"biyotip AUROC {r['probe bio']}" for r in rows))
