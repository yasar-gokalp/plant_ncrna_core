"""
FX-F1 ve F1b (docs/kill_test_protocol.md, "Fizibilite testi"; koşmadan önce sabitlendi).
F1 : CNN skoru karıştırıcıların üstüne bilgi ekliyor mu? Kriter: Δ alt %95 GA > 0, en az 2/3 toplulukta.
F1b: Sinyal motif mi kompozisyon mu? CNN dinükleotid-korumalı karıştırılmış dizilerle yeniden eğitilir.
     Kriter: Δ(gerçek) − Δ(karıştırılmış) alt %95 GA > 0, en az 2/3 toplulukta.
İkincil (bilgi): 4-mer LR, 5-mer LR, dinükleotid RF.
Kullanım: python kill_tests/fx_f1_signal.py [--epochs 60 --seeds 3 --skip-secondary]
"""
import argparse
import os

import _common as C
import fx_common as FX
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--epochs", type=int, default=60)
ap.add_argument("--seeds", type=int, default=3)
ap.add_argument("--skip-secondary", action="store_true")
a = ap.parse_args()

pos, ens, conf, seqs = FX.load_items()
folds = C.published_folds(pos)
shuf = FX.shuffled_map(seqs, seed=7)
cnn = FX.CNN(epochs=a.epochs, seeds=tuple(range(a.seeds)))
reps = {"CNN": cnn}
if not a.skip_secondary:
    reps.update({"4-mer LR": FX.KmerLR(4), "5-mer LR": FX.KmerLR(5), "Dinük RF": FX.DinucRF()})

rows, ok_f1, ok_f1b = [], 0, 0
for e, draws in ens.items():
    res = {}
    for name, sc in reps.items():
        res[name] = FX.run_stack(pos, draws, folds, conf, seqs, sc, seed=10 * e)
        d, lo, hi = FX.paired_delta(res[name])
        rows.append({"test": "F1", "temsil": name, "topluluk": f"E{e}", "Δ": round(d, 4), "alt": round(lo, 4),
                     "üst": round(hi, 4), "A": round(FX.roc_auc_score(res[name].y, res[name].A), 4),
                     "B": round(FX.roc_auc_score(res[name].y, res[name].B), 4),
                     "S tek başına": round(FX.roc_auc_score(res[name].y, res[name].S), 4)})
        print(f"E{e} {name:9s}: A {rows[-1]['A']:.3f} | B {rows[-1]['B']:.3f} | S {rows[-1]['S tek başına']:.3f} | "
              f"Δ {d:+.3f} [{lo:+.3f}, {hi:+.3f}]", flush=True)
        res[name].to_csv(os.path.join(C.RES, f"fx_f1_{name.replace(' ', '_').replace('-', '')}_E{e}.csv"), index=False)
    ok_f1 += rows[-len(reps)]["alt"] > 0          # CNN satırı (ilk temsil)
    rs = FX.run_stack(pos, draws, folds, conf, seqs, cnn, seed=10 * e, seq_map=shuf)
    rs.to_csv(os.path.join(C.RES, f"fx_f1b_CNN_shuffled_E{e}.csv"), index=False)
    ds, los, his = FX.paired_delta(rs)
    dd, lod, hid = FX.diff_of_deltas(res["CNN"], rs)
    ok_f1b += lod > 0
    rows.append({"test": "F1b", "temsil": "CNN karıştırılmış", "topluluk": f"E{e}", "Δ": round(ds, 4),
                 "alt": round(los, 4), "üst": round(his, 4)})
    rows.append({"test": "F1b fark", "temsil": "Δ(gerçek) − Δ(karıştırılmış)", "topluluk": f"E{e}",
                 "Δ": round(dd, 4), "alt": round(lod, 4), "üst": round(hid, 4)})
    print(f"E{e} CNN karıştırılmış: Δ {ds:+.3f} [{los:+.3f}, {his:+.3f}] | fark {dd:+.3f} [{lod:+.3f}, {hid:+.3f}]",
          flush=True)

T = pd.DataFrame(rows)
T.to_csv(os.path.join(C.RES, "fx_f1_summary.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + T.to_string(index=False))
cnn_rows = T[(T.test == "F1") & (T.temsil == "CNN")]
C.record("FX-F1 Sinyal (CNN)", ok_f1 >= 2,
         "Δ " + " ".join(f"{r.Δ:+.3f} [{r.alt:+.3f}, {r.üst:+.3f}]" for r in cnn_rows.itertuples()) + f"; {ok_f1}/3 alt>0")
fr = T[T.test == "F1b fark"]
C.record("FX-F1b Motif özgüllüğü", ok_f1b >= 2,
         "Δ(gerçek)−Δ(karıştırılmış) " + " ".join(f"{r.Δ:+.3f} [{r.alt:+.3f}, {r.üst:+.3f}]" for r in fr.itertuples()) +
         f"; {ok_f1b}/3 alt>0")
