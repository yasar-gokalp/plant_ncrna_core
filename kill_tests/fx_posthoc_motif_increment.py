"""
POST-HOC (Değişiklik 11) — motif artışı: FX-F2 / FX-FM G1 pozitif kontrolünün düzeltilmiş hali. Hükümleri DEĞİŞTİRMEZ.
Sorun: F2/G1, motifi E0'ın gerçek dizilerine ekleyip "Δ alt GA > 0" sorar; E0'da motifsiz Δ zaten > 0 olduğundan
motif hiç etki etmese de geçebilir. Düzeltilmiş ölçüt: artış = Δ(motifli) − Δ(motifsiz), aynı E0 çekilişi, aynı dış/iç
fold'lar ve tohumlar (tek fark motif), eşleştirilmiş id bootstrap (fx_common.diff_of_deltas).
Kriter (koşmadan önce sabit): f'de "görür" = artış alt %95 GA > 0. Rapor: görülen en küçük f.
Kullanım: python kill_tests/fx_posthoc_motif_increment.py [--reps fm,cnn]
"""
import argparse
import os

import _common as C
import fm_common as FM
import fx_common as FX
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ap = argparse.ArgumentParser()
ap.add_argument("--reps", default="fm,cnn")
a = ap.parse_args()

pos, ens, conf, seqs = FX.load_items()
folds = C.published_folds(pos)


class EmbLR:
    def __init__(self):
        self.E = FM.load_cache(FM.PRIMARY)

    def fit_predict(self, tr_seqs, ytr, te_seqs, seed=0):
        X = lambda ss: np.stack([self.E[FM.key(s)] for s in ss])  # noqa: E731
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000))
        return m.fit(X(tr_seqs), ytr).predict_proba(X(te_seqs))[:, 1]


REPS = {"fm": ("PlantRNA-FM", EmbLR), "cnn": ("CNN", FX.CNN)}
rows = []
for r in a.reps.split(","):
    label, cls = REPS[r]
    sc = cls()
    base = FX.run_stack(pos, ens[0], folds, conf, seqs, sc, seed=0)
    d0, l0, h0 = FX.paired_delta(base)
    print(f"[{label}] motifsiz E0: Δ {d0:+.3f} [{l0:+.3f}, {h0:+.3f}]", flush=True)
    for f in (0.2, 0.4, 0.6):
        pm, motif, chosen = FX.planted_map(seqs, list(pos.id), f, seed=11)
        pl = FX.run_stack(pos, ens[0], folds, conf, seqs, sc, seed=0, seq_map=pm)
        d, lo, hi = FX.paired_delta(pl)
        inc, ilo, ihi = FX.diff_of_deltas(pl, base)        # Δ(motifli) − Δ(motifsiz)
        rows.append({"temsil": label, "f": f, "Δ motifsiz": round(d0, 4), "Δ motifli": round(d, 4),
                     "artış": round(inc, 4), "alt": round(ilo, 4), "üst": round(ihi, 4), "görür": ilo > 0})
        print(f"[{label}] f={f}: Δ motifli {d:+.3f} | artış {inc:+.3f} [{ilo:+.3f}, {ihi:+.3f}] -> "
              f"{'GÖRÜR' if ilo > 0 else 'görmez'}", flush=True)
    T = pd.DataFrame([x for x in rows if x["temsil"] == label])
    fmin = T[T.görür].f.min() if T.görür.any() else None
    C.record(f"[post-hoc] Motif artışı ({label})", bool(T.görür.any()),
             " | ".join(f"f={x.f}: {x.artış:+.3f} [{x.alt:+.3f}, {x.üst:+.3f}]" for x in T.itertuples()) +
             f"; görülen en küçük f = {fmin}")

T = pd.DataFrame(rows)
T.to_csv(os.path.join(C.RES, "fx_posthoc_motif_increment.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + T.to_string(index=False))
