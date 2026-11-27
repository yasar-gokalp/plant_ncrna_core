"""
FX-F2 Güç / pozitif kontrol (koşmadan önce sabitlendi).
Pozitiflerin f oranına aynı rastgele 10-mer motif 2 kopya, yer değiştirmeyle (uzunluk korunur, CNN'in gördüğü
merkez 3000 nt içinde) yerleştirilir; F1 hattı (CNN, E0) bunu karıştırıcıların üstüne yakalıyor mu?
f ∈ {0.2, 0.4, 0.6} (Değişiklik 8: 0.6 eklendi). Yakalama = Δ alt %95 GA > 0.
Kullanım: python kill_tests/fx_f2_power.py [--epochs 60 --seeds 3]
"""
import argparse
import os

import _common as C
import fx_common as FX
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--epochs", type=int, default=60)
ap.add_argument("--seeds", type=int, default=3)
a = ap.parse_args()

pos, ens, conf, seqs = FX.load_items()
folds = C.published_folds(pos)
cnn = FX.CNN(epochs=a.epochs, seeds=tuple(range(a.seeds)))
rows = []
for f in (0.2, 0.4, 0.6):
    pm, motif, chosen = FX.planted_map(seqs, list(pos.id), f, seed=11)
    r = FX.run_stack(pos, ens[0], folds, conf, seqs, cnn, seed=0, seq_map=pm)
    d, lo, hi = FX.paired_delta(r)
    rows.append({"f": f, "motif": motif, "motifli pozitif": len(chosen), "Δ": round(d, 4), "alt": round(lo, 4),
                 "üst": round(hi, 4), "yakalandı": lo > 0,
                 "S tek başına": round(FX.roc_auc_score(r.y, r.S), 4)})
    print(f"f={f}: motif {motif}, {len(chosen)} pozitif | Δ {d:+.3f} [{lo:+.3f}, {hi:+.3f}] -> "
          f"{'YAKALANDI' if lo > 0 else 'yakalanamadı'}", flush=True)
T = pd.DataFrame(rows)
T.to_csv(os.path.join(C.RES, "fx_f2_power.csv"), index=False)
det = T[T.yakalandı].f.min() if T.yakalandı.any() else None
C.record("FX-F2 Güç (pozitif kontrol)", bool(T.yakalandı.any()),
         " | ".join(f"f={r.f}: Δ {r.Δ:+.3f} [{r.alt:+.3f}, {r.üst:+.3f}]" for r in T.itertuples()) +
         f"; en küçük yakalanan f = {det}")
