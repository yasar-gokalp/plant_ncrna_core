"""
FX-FM G1–G3 (docs/kill_test_protocol.md, "Fizibilite testi 2"; koşmadan önce sabitlendi).
Skorlayıcı: dondurulmuş gömme (cache/fm_<model>.npz) + StandardScaler + L2 lojistik regresyon (C=0.1, sınıf ağırlıklı),
FX ile aynı çapraz fit ve istifleme (fx_common.run_stack).
 G1 Duyarlılık: FX-F2 ile aynı motif yerleştirme (E0, f 0.2/0.4/0.6, tohum 11); geçme = en az bir f'de Δ alt GA > 0
 G2 Sinyal    : Δ = B − A alt %95 GA > 0, en az 2/3 toplulukta
 G3 Özgüllük  : Δ(gerçek) − Δ(dinükleotid-karıştırılmış, tohum 7) alt %95 GA > 0, en az 2/3 toplulukta
Kapılar sırayla; bir kapı kalırsa sonrakiler koşulmaz. G4 (aşinalık) yalnız G2 ve G3 geçerse, ayrı betikle.
Önce: python kill_tests/fm_embed.py --model plantrnafm
Kullanım: python kill_tests/fx_fm.py [--model plantrnafm]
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
ap.add_argument("--model", default=FM.PRIMARY, choices=list(FM.MODELS))
a = ap.parse_args()
LABEL = FM.MODELS[a.model]
TAG = f"FX-FM [{LABEL}]"

need, seqs, info = FM.needed_sequences()
EMB = FM.load_cache(a.model)
miss = [k for k in need if k not in EMB]
assert not miss, f"{len(miss)} dizinin gömmesi yok; önce fm_embed.py --model {a.model}"


class EmbLR:
    def fit_predict(self, tr_seqs, ytr, te_seqs, seed=0):
        X = lambda ss: np.stack([EMB[FM.key(s)] for s in ss])  # noqa: E731
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000))
        return m.fit(X(tr_seqs), ytr).predict_proba(X(te_seqs))[:, 1]


pos, ens, conf, _ = FX.load_items()
folds = C.published_folds(pos)
sc = EmbLR()
rows = []
auc = FX.roc_auc_score


def fmt(d, lo, hi):
    return f"{d:+.3f} [{lo:+.3f}, {hi:+.3f}]"


def save_and_verdict(verdict):
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(C.RES, f"fx_fm_{a.model}_summary.csv"), index=False)
    pd.set_option("display.width", 250)
    print("\n" + T.to_string(index=False))
    print(f"\n===== HÜKÜM ({LABEL}): {verdict} =====")
    if a.model != FM.PRIMARY:
        print("[ikincil model: bilgi amaçlı, protokol hükmünü etkilemez]")
    raise SystemExit(0)


# ---------------- G1 ----------------
print("=== G1 Duyarlılık (motif yerleştirme, E0) ===", flush=True)
caught = []
for f in (0.2, 0.4, 0.6):
    pm, motif, chosen = FX.planted_map(seqs, list(pos.id), f, seed=11)
    r = FX.run_stack(pos, ens[0], folds, conf, seqs, sc, seed=0, seq_map=pm)
    d, lo, hi = FX.paired_delta(r)
    caught.append((f, lo > 0))
    rows.append({"kapı": "G1", "koşul": f"f={f}", "Δ": round(d, 4), "alt": round(lo, 4), "üst": round(hi, 4),
                 "A": round(auc(r.y, r.A), 4), "B": round(auc(r.y, r.B), 4), "S tek başına": round(auc(r.y, r.S), 4)})
    print(f"f={f}: motif {motif}, {len(chosen)} pozitif | Δ {fmt(d, lo, hi)} -> "
          f"{'YAKALANDI' if lo > 0 else 'yakalanamadı'}", flush=True)
g1 = any(c for _, c in caught)
fmin = min((f for f, c in caught if c), default=None)
C.record(f"{TAG} G1 Duyarlılık", g1, " | ".join(f"{r['koşul']}: Δ {fmt(r['Δ'], r['alt'], r['üst'])}"
                                                  for r in rows if r["kapı"] == "G1") + f"; en küçük yakalanan f = {fmin}")
if not g1:
    save_and_verdict("ÖLÇÜLEMEZ — temsil bu soruya kör (motif f = 0,6'da bile yakalanmadı); G2–G4 koşulmadı")

# ---------------- G2 ----------------
print("\n=== G2 Sinyal (gerçek diziler) ===", flush=True)
real, ok2 = {}, 0
for e, draws in ens.items():
    r = FX.run_stack(pos, draws, folds, conf, seqs, sc, seed=10 * e)
    r.to_csv(os.path.join(C.RES, f"fx_fm_{a.model}_g2_E{e}.csv"), index=False)
    real[e] = r
    d, lo, hi = FX.paired_delta(r)
    ok2 += lo > 0
    rows.append({"kapı": "G2", "koşul": f"E{e}", "Δ": round(d, 4), "alt": round(lo, 4), "üst": round(hi, 4),
                 "A": round(auc(r.y, r.A), 4), "B": round(auc(r.y, r.B), 4), "S tek başına": round(auc(r.y, r.S), 4)})
    print(f"E{e}: A {auc(r.y, r.A):.3f} | B {auc(r.y, r.B):.3f} | S {auc(r.y, r.S):.3f} | Δ {fmt(d, lo, hi)}",
          flush=True)
g2 = ok2 >= 2
C.record(f"{TAG} G2 Sinyal", g2, " ".join(f"{r['koşul']} Δ {fmt(r['Δ'], r['alt'], r['üst'])}"
                                         for r in rows if r["kapı"] == "G2") + f"; {ok2}/3 alt>0")
if not g2:
    save_and_verdict(f"BÜYÜK İHTİMALLE OLMAZ — temsil, pozitiflerin %{int(fmin * 100)}'inde bulunan bir motifi "
                     f"görebiliyordu ama gerçek veride karıştırıcıların üstüne tekrarlanan bilgi eklemedi ({ok2}/3); "
                     "G3–G4 koşulmadı")

# ---------------- G3 ----------------
print("\n=== G3 Özgüllük (dinükleotid-karıştırılmış diziler) ===", flush=True)
shuf = FX.shuffled_map(seqs, seed=7)
ok3 = 0
for e, draws in ens.items():
    rs = FX.run_stack(pos, draws, folds, conf, seqs, sc, seed=10 * e, seq_map=shuf)
    rs.to_csv(os.path.join(C.RES, f"fx_fm_{a.model}_g3_shuffled_E{e}.csv"), index=False)
    dd, lo, hi = FX.diff_of_deltas(real[e], rs)
    ok3 += lo > 0
    rows.append({"kapı": "G3", "koşul": f"E{e} Δ(gerçek)−Δ(karıştırılmış)", "Δ": round(dd, 4), "alt": round(lo, 4),
                 "üst": round(hi, 4), "S tek başına": round(auc(rs.y, rs.S), 4)})
    print(f"E{e}: karıştırılmış S {auc(rs.y, rs.S):.3f} | fark {fmt(dd, lo, hi)}", flush=True)
g3 = ok3 >= 2
C.record(f"{TAG} G3 Özgüllük", g3, " ".join(f"{r['koşul'].split()[0]} {fmt(r['Δ'], r['alt'], r['üst'])}"
                                           for r in rows if r["kapı"] == "G3") + f"; {ok3}/3 alt>0")
if not g3:
    save_and_verdict(f"OLMAZ: KOMPOZİSYON — sinyal ({ok2}/3) dinükleotid kompozisyonuyla açıklanıyor ({ok3}/3); "
                     "G4 koşulmadı")
save_and_verdict("G1–G3 GEÇTİ — G4 (aşinalık kontrolü) gerekli; hüküm G4'ten sonra")
