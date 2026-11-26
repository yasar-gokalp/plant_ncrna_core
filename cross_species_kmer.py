"""
cross_species_kmer.py — Tür-dışı test (3. adım): Set A'nın Arabidopsis kısmında eğit,
diğer türlerde test et. k-mer modelleri + len/GC taban çizgisi (+ varsa EVlncRNA-net skorları).

Tasarım (Set A tür x etiket dağılımına göre):
  Eğitim : Arabidopsis 128 poz / 282 neg
  Test 1 : Zea mays 16 poz / 32 neg                     -> AUROC [%95 bootstrap GA]
  Test 2 : Monokotlar (Zm + Ta + Os) 22 poz / 42 neg     -> AUROC [%95 GA]
  Test 3 : Arabidopsis dışı dikotlar 12 poz / 0 neg      -> sadece sensitivity (negatif yok)
  Referans: Arabidopsis içi 5-kat gen-gruplu CV (aynı modeller) -> AUROC ve sensitivity

Uyarılar:
  - Set A negatifleri eşleştirilmemiş (HT lncRNA + mRNA). Mısır testinde de uzunluk kısayolu
    mevcut olabilir; bunu len+GC taban çizgisi gösterir.
  - Dikotlarda negatif olmadığı için AUROC hesaplanamaz; sensitivity eşik bağımlıdır
    (RF/EVlncRNA-net: p>=0.5, SVM: decision>=0).

EVlncRNA-net skorları: EVlncRNA-net klasöründe cross_species_evlncrnanet.py çalıştırıldıysa
EVNET_SCORES ortam değişkeniyle (varsayılan aşağıda) okunur ve tabloya eklenir.

Çalıştırma (plant_ncrna_core kökünden):  python cross_species_kmer.py
"""
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

import run_cross_benchmark_rf_svm as R

warnings.filterwarnings("ignore")
EVNET_SCORES = os.environ.get(
    "EVNET_SCORES", "/home/yasar/Desktop/EVlncRNA_net/EVLncRNA-net/cross_species_evlncrnanet_scores.csv")
MONOCOTS = {"Zea mays", "Triticum aestivum", "Oryza sativa"}
rng = np.random.default_rng(42)


def lengc(df):
    return np.array([[len(s), (s.count("G") + s.count("C")) / max(len(s), 1)] for s in df["seq"]])


def make(name):
    if name == "len+GC RF":
        return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42)
    return R.make_model("RF" if name.endswith("RF") else "SVM")


def is_pos(name, s):
    return s >= (0.0 if name.endswith("SVM") else 0.5)


def auc_ci(y, s):
    if len(set(y)) < 2:
        return np.nan, np.nan, np.nan
    lo, hi = R.boot_ci(y, s)
    return roc_auc_score(y, s), lo, hi


def main():
    A = R.load_set_A()
    F = R.features(A)
    F["len+GC"] = lengc(A)
    y = A["label"].values
    sp = A["species"].values
    ath = sp == "Arabidopsis thaliana"
    zm = sp == "Zea mays"
    mono = np.isin(sp, list(MONOCOTS))
    dicot = ~ath & ~mono
    groups = A["group"].values

    print(f"Eğitim (Ath): {y[ath].sum()} poz / {(1 - y[ath]).sum()} neg")
    print(f"Mısır: {y[zm].sum()}/{(1 - y[zm]).sum()} | Monokot: {y[mono].sum()}/{(1 - y[mono]).sum()} | "
          f"Diğer dikot: {y[dicot].sum()} poz, {(1 - y[dicot]).sum()} neg")

    # sızıntı: Ath dışı test dizileri Ath eğitimiyle örtüşüyor mu?
    leak = R.leaked_mask(A.loc[~ath, "seq"], A.loc[ath, "seq"])
    print(f"Ath-dışı test dizilerinden Ath eğitimiyle >=%50 12-mer örtüşen: {leak.sum()}/{(~ath).sum()}")

    models = {"len+GC RF": "len+GC", "Dinük RF": "Dinük(16)", "3-mer SVM": "3-mer(64)", "3-mer RF": "3-mer(64)"}
    scores = {}
    rows = []
    for name, feat in models.items():
        X = F[feat]
        # Ath içi referans CV
        oof = np.zeros(ath.sum())
        Xa, ya, ga = X[ath], y[ath], groups[ath]
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=42).split(Xa, ya, ga):
            oof[te] = R.score(make(name).fit(Xa[tr], ya[tr]), Xa[te])
        # Ath'de eğit, diğerlerinde test et
        m = make(name).fit(X[ath], y[ath])
        s = np.full(len(y), np.nan)
        s[~ath] = R.score(m, X[~ath])
        scores[name] = s
        rows.append(summarize(name, ya, oof, y, s, zm, mono, dicot))

    if os.path.exists(EVNET_SCORES):
        ev = pd.read_csv(EVNET_SCORES).set_index("id")
        s = A["id"].map(ev["prob"]).values.astype(float)
        ref = pd.read_csv(EVNET_SCORES.replace("cross_species_evlncrnanet_scores", "cross_species_evlncrnanet_athcv")) \
            if os.path.exists(EVNET_SCORES.replace("cross_species_evlncrnanet_scores", "cross_species_evlncrnanet_athcv")) else None
        if ref is not None:
            ref = ref.set_index("id").loc[A.loc[ath, "id"]]
            rows.append(summarize("EVlncRNA-net", ref["label"].values, ref["prob"].values, y, s, zm, mono, dicot))
        else:
            rows.append(summarize("EVlncRNA-net", None, None, y, s, zm, mono, dicot))
    else:
        print(f"(EVlncRNA-net skor dosyası yok: {EVNET_SCORES} — tablo onsuz)")

    res = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print("\n=== TÜR-DIŞI TEST (Ath'de eğit) | AUROC [%95 GA] ===")
    print(res.to_string(index=False))
    res.to_csv("cross_species_results.csv", index=False)
    print("\nKaydedildi: cross_species_results.csv")


def summarize(name, ya, oof, y, s, zm, mono, dicot):
    def fmt(t):
        return "n/a" if np.isnan(t[0]) else f"{t[0]:.3f} [{t[1]:.2f}-{t[2]:.2f}]"

    row = {"Model": name}
    if ya is not None:
        row["Ath içi CV AUROC"] = fmt(auc_ci(ya, oof))
        row["Ath içi Sens"] = f"{is_pos(name, oof[ya == 1]).mean():.2f}"
    else:
        row["Ath içi CV AUROC"] = "—"
        row["Ath içi Sens"] = "—"
    row["Mısır AUROC"] = fmt(auc_ci(y[zm], s[zm]))
    row["Mısır Sens"] = f"{is_pos(name, s[zm & (y == 1)]).mean():.2f} ({is_pos(name, s[zm & (y == 1)]).sum()}/{(zm & (y == 1)).sum()})"
    row["Monokot AUROC"] = fmt(auc_ci(y[mono], s[mono]))
    d = dicot & (y == 1)
    row["Diğer dikot Sens"] = f"{is_pos(name, s[d]).mean():.2f} ({is_pos(name, s[d]).sum()}/{d.sum()})"
    return row


if __name__ == "__main__":
    main()
