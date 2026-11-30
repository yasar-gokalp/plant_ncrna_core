"""A3 — CLAIMS bulgu 1'deki "gen düzeyinde yeniden eğitim: EVlncRNA-net 0,849; 3-mer SVM'e karşı Δ +0,064
[+0,026, +0,107]" sayısını yeniden üretir. Yeniden eğitim gerekmez: EVlncRNA-net OOF'u ve fold ataması
evlncrnanet_audit/plant_group_cv_oof.csv'de. 3-mer SVM aynı fold'larla (birebir aynı test kümeleri) eğitilir.
Δ = AUROC(EVlncRNA-net) − AUROC(3-mer SVM), 2000 bootstrap; iki şema raporlanır (hangisinin kullanıldığı
bilinmiyor): (a) sınıf-tabakalı satır bootstrap'ı, (b) gen grubu (küme) bootstrap'ı.
Kullanım (repo kökünden): python kill_tests/audit/a3_setA_3mer_vs_evnet.py
Çıktı: results/audit/a3_setA_3mer_vs_evnet.csv (+ OOF), ekrana özet."""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)
os.chdir(ROOT)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

import run_cross_benchmark_rf_svm as R  # noqa: E402

N_BOOT, SEED = 2000, 42
OUT = os.path.join(ROOT, "results", "audit")
os.makedirs(OUT, exist_ok=True)

g = R.load_set_A().reset_index(drop=True)
oof = pd.read_csv(os.path.join(ROOT, "evlncrnanet_audit", "plant_group_cv_oof.csv"))
assert list(oof.id) == list(g.id), "OOF ile set_A_groups sırası/id'leri uyuşmuyor"
assert (oof.label.values == g.label.values).all(), "etiketler uyuşmuyor"
y, ev, fold, grp = g.label.values.astype(int), oof.prob.values, oof.fold.values, g.group.values
assert set(fold) == {0, 1, 2, 3, 4}

X = np.asarray(R.features(g)["3-mer(64)"])
svm = np.zeros(len(y))
for k in range(5):
    tr, te = fold != k, fold == k
    m = R.make_model("SVM").fit(X[tr], y[tr])
    svm[te] = R.score(m, X[te])
pd.DataFrame({"id": g.id, "label": y, "group": grp, "fold": fold, "evnet": ev, "svm3": svm}).to_csv(
    os.path.join(OUT, "a3_setA_oof_evnet_svm3.csv"), index=False)

a_ev, a_sv = roc_auc_score(y, ev), roc_auc_score(y, svm)
d0 = a_ev - a_sv


def boot(draw):
    rng = np.random.default_rng(SEED)
    v = []
    for _ in range(N_BOOT):
        idx = draw(rng)
        if len(set(y[idx])) == 2:
            v.append((roc_auc_score(y[idx], ev[idx]) - roc_auc_score(y[idx], svm[idx]),
                      roc_auc_score(y[idx], ev[idx])))
    v = np.array(v)
    return np.percentile(v[:, 0], [2.5, 97.5]), np.percentile(v[:, 1], [2.5, 97.5])


pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
strat = boot(lambda r: np.concatenate([r.choice(pos, len(pos)), r.choice(neg, len(neg))]))
ug = np.unique(grp)
mem = {u: np.where(grp == u)[0] for u in ug}
clus = boot(lambda r: np.concatenate([mem[u] for u in r.choice(ug, len(ug))]))

rows = [{"şema": "sınıf-tabakalı", "AUROC EVlncRNA-net": a_ev, "EV GA alt": strat[1][0], "EV GA üst": strat[1][1],
         "AUROC 3-mer SVM": a_sv, "Δ": d0, "Δ GA alt": strat[0][0], "Δ GA üst": strat[0][1]},
        {"şema": "gen grubu", "AUROC EVlncRNA-net": a_ev, "EV GA alt": clus[1][0], "EV GA üst": clus[1][1],
         "AUROC 3-mer SVM": a_sv, "Δ": d0, "Δ GA alt": clus[0][0], "Δ GA üst": clus[0][1]}]
T = pd.DataFrame(rows)
T.to_csv(os.path.join(OUT, "a3_setA_3mer_vs_evnet.csv"), index=False)
print(f"n={len(y)} ({y.sum()} poz), {len(ug)} gen grubu, fold'lar EVlncRNA-net OOF'undan")
print(T.round(4).to_string(index=False))
print("\nBelgedeki iddia: EVlncRNA-net 0,849; Δ +0,064 [+0,026, +0,107]")
