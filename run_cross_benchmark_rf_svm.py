"""
run_cross_benchmark_rf_svm.py — Set A (EVlncRNA-net bitki) ve Set B (84 eşleştirilmiş çift)
üzerinde ortak benchmark + çapraz test (A->B, B->A).

Özellikler (iki set için aynı): dinükleotit (16) ve 3-mer (64), uzunluğa normalize frekans.
Modeller: RF (n_estimators=100, max_depth=4, random_state=42)
          RBF-SVM (StandardScaler + SVC(probability=True, class_weight='balanced')).
          SVM AUROC'u decision_function ile hesaplanır (Platt ölçekleme iç CV kullandığı için
          sıralamayı bozabilir; decision_function deterministik ve monotondur).

Değerlendirme:
  1) İç CV: StratifiedGroupKFold(5). A: set_A_groups.csv grupları; B: utils.merged_groups (75 grup).
     Fold ortalaması ± SS (seed 42) + pooled OOF AUROC (seed 42) + 10 seed üzerinden pooled OOF ort ± SS.
  2) Çapraz test: A tamamı -> B; B tamamı -> A. AUROC + %95 tabakalı bootstrap GA.
     B -> A ayrıca yalnız Arabidopsis alt kümesinde (tür kayması karıştırıcısını ayırmak için).
  3) Sızıntısız çapraz test: test dizilerinden, eğitim setindeki herhangi bir diziyle
     12-mer containment >= 0.5 olanlar çıkarılır.

Not: Set B'deki 9 tekrarlı negatif satır (aynı transkript birden çok çiftte) iç CV'de korunur
(birleşik gruplarla), çapraz testte tekilleştirilir (159 benzersiz dizi).

Çalıştırma (plant_ncrna_core kökünden):  python run_cross_benchmark_rf_svm.py
Yollar ortam değişkenleriyle değiştirilebilir: SET_A_DIR, SET_A_GROUPS, SET_B_CSV, SET_B_FASTA
"""
import itertools
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from utils import merged_groups

warnings.filterwarnings("ignore")  # sklearn fold/sınıf uyarıları çıktıyı boğuyor

from utils import REFSEQ_DIR, SET_A_DIR  # noqa: F401 (REFSEQ_DIR diğer betikler için)
SET_A_GROUPS = os.environ.get("SET_A_GROUPS", "data/raw/set_A_groups.csv")
SET_B_CSV = os.environ.get("SET_B_CSV", "data/raw/strictly_matched_cohort.csv")
SET_B_FASTA = os.environ.get("SET_B_FASTA", "data/raw/cohort_84_pairs.fa")

K_LEAK = 12
LEAK_T = 0.5
N_BOOT = 1000
SEEDS = [42] + list(range(9))  # 10 tohum; 42 = mevcut benchmark tohumu
rng = np.random.default_rng(42)


# ---------- veri ----------
MIN_LEN = 200
_NON_ACGT = re.compile(r"[^ACGT]")


def _warn(msg):
    # stderr'e yazılır: warnings.filterwarnings("ignore") ile susturulamaz (öldürme testi A4).
    print(f"UYARI [read_fasta]: {msg}", file=sys.stderr, flush=True)


def read_fasta(path):
    """FASTA okur -> {id: dizi (büyük harf, U->T)}.
    Başlıksız dizi satırı -> ValueError. Yinelenen ID (son kayıt tutulur), boş dizi, ACGT dışı karakter
    ve <200 nt diziler için stderr'e uyarı yazar (davranış değişmez; skorlar ACGT dışı k-mer'leri saymaz)."""
    seqs, cur, dups = {}, None, []
    with open(path) as fh:
        for ln, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                h = line[1:].split()[0]
                parts = h.split("|")
                cur = parts[3] if len(parts) >= 4 else h
                if cur in seqs:
                    dups.append(cur)
                seqs[cur] = []
            else:
                if cur is None:
                    raise ValueError(f"{path}: {ln}. satırda başlıksız dizi — FASTA kaydı '>' ile başlamalı")
                seqs[cur].append(line.upper())
    out = {k: "".join(v).replace("U", "T") for k, v in seqs.items()}
    name = os.path.basename(path)
    if dups:
        _warn(f"{name}: {len(dups)} yinelenen ID; yalnız son kayıt tutuldu (ör. {sorted(set(dups))[:3]})")
    empty = [k for k, v in out.items() if not v]
    if empty:
        _warn(f"{name}: {len(empty)} boş dizi; skorları anlamsız (ör. {empty[:3]})")
    bad = {k: len(_NON_ACGT.findall(v)) / len(v) for k, v in out.items() if v and _NON_ACGT.search(v)}
    if bad:
        _warn(f"{name}: {len(bad)} dizide ACGT dışı karakter (en yüksek oran %{100 * max(bad.values()):.0f}); "
              f"bu k-mer'ler sayılmaz, frekanslar geçerli k-mer'lere göre normalize edilir")
    short = [k for k, v in out.items() if 0 < len(v) < MIN_LEN]
    if short:
        _warn(f"{name}: {len(short)} dizi <{MIN_LEN} nt (lncRNA tanımı dışında; skor güvenilir değil)")
    return out


def load_set_A():
    seqs = {}
    for split in ("train", "test"):
        seqs.update(read_fasta(os.path.join(SET_A_DIR, f"plant_{split}.fa")))
    g = pd.read_csv(SET_A_GROUPS)
    missing = [i for i in g["id"] if i not in seqs]
    assert not missing, f"Set A: {len(missing)} id FASTA'da yok, ör. {missing[:3]}"
    g["seq"] = g["id"].map(seqs)
    return g


def load_set_B():
    c = pd.read_csv(SET_B_CSV)
    seqs = read_fasta(SET_B_FASTA)
    missing = [i for i in c["id"] if i not in seqs]
    assert not missing, f"Set B: {len(missing)} id FASTA'da yok"
    c["seq"] = c["id"].map(seqs)
    c["species"] = "Arabidopsis thaliana"
    c["group"] = merged_groups(c, n_pairs=len(c) // 2)
    return c


# ---------- özellikler ----------
K2 = ["".join(p) for p in itertools.product("ACGT", repeat=2)]
K3 = ["".join(p) for p in itertools.product("ACGT", repeat=3)]


def kfreq(seq, kmers, k):
    idx = {m: i for i, m in enumerate(kmers)}
    v = np.zeros(len(kmers))
    for i in range(len(seq) - k + 1):
        j = idx.get(seq[i:i + k])
        if j is not None:
            v[j] += 1
    # Geçerli (yalnız ACGT) k-mer sayısına göre normalize: ACGT dışı karakter yoksa bu sayı
    # len(seq)-k+1'e eşittir ve sonuç önceki sürümle birebir aynıdır (öldürme testi A4).
    tot = v.sum()
    return v / (tot if tot > 0 else 1)


def features(df):
    return {
        "Dinük(16)": np.array([kfreq(s, K2, 2) for s in df["seq"]]),
        "3-mer(64)": np.array([kfreq(s, K3, 3) for s in df["seq"]]),
    }


# ---------- modeller ----------
def make_model(name):
    if name == "RF":
        return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42)
    return make_pipeline(StandardScaler(),
                         SVC(kernel="rbf", probability=True, class_weight="balanced", random_state=42))


def score(model, X):
    if hasattr(model, "decision_function") and not isinstance(model, RandomForestClassifier):
        return model.decision_function(X)
    return model.predict_proba(X)[:, 1]


def boot_ci(y, s):
    y, s = np.asarray(y), np.asarray(s)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    vals = [roc_auc_score(y[i], s[i]) for i in
            (np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))]) for _ in range(N_BOOT))]
    return np.percentile(vals, [2.5, 97.5])


# ---------- iç CV ----------
def within_cv(X, y, groups, mname):
    fold_aucs, pooled = [], []
    for seed in SEEDS:
        oof = np.zeros(len(y))
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(X, y, groups):
            m = make_model(mname).fit(X[tr], y[tr])
            oof[te] = score(m, X[te])
            if seed == 42:  # fold AUROC'ları mevcut benchmark ile aynı tohumdan
                fold_aucs.append(roc_auc_score(y[te], oof[te]))
        pooled.append(roc_auc_score(y, oof))
    return np.mean(fold_aucs), np.std(fold_aucs), np.mean(pooled), np.std(pooled)


# ---------- sızıntı ----------
def kmer_set(s):
    return {s[i:i + K_LEAK] for i in range(len(s) - K_LEAK + 1)}


def leaked_mask(test_seqs, train_seqs):
    tr = [kmer_set(s) for s in train_seqs]
    out = []
    for s in test_seqs:
        k = kmer_set(s)
        best = max((len(k & t) for t in tr), default=0) / max(1, len(k))
        out.append(best >= LEAK_T)
    return np.array(out)


def main():
    A, B = load_set_A(), load_set_B()
    B_u = B.drop_duplicates("id").reset_index(drop=True)  # çapraz test için tekil
    FA, FB, FBu = features(A), features(B), features(B_u)
    yA, yB, yBu = A["label"].values, B["label"].values, B_u["label"].values
    ath = (A["species"] == "Arabidopsis thaliana").values

    print(f"Set A: {len(A)} dizi ({yA.sum()} poz / {(1 - yA).sum()} neg), {A['group'].nunique()} grup")
    print(f"Set B: {len(B)} satır, {B['group'].nunique()} birleşik grup; çapraz test için {len(B_u)} benzersiz dizi")

    # sızıntı maskeleri
    leak_B_in_A = leaked_mask(B_u["seq"], A["seq"])   # A->B testinde çıkarılacak B dizileri
    leak_A_in_B = leaked_mask(A["seq"], B_u["seq"])   # B->A testinde çıkarılacak A dizileri
    exact = len(set(A["seq"]) & set(B_u["seq"]))
    print(f"\nSetler arası birebir aynı dizi: {exact}")
    print(f"B dizilerinden A ile >=%{int(LEAK_T*100)} 12-mer örtüşen: {leak_B_in_A.sum()}/{len(B_u)} "
          f"(poz {(leak_B_in_A & (yBu == 1)).sum()}, neg {(leak_B_in_A & (yBu == 0)).sum()})")
    print(f"A dizilerinden B ile >=%{int(LEAK_T*100)} 12-mer örtüşen: {leak_A_in_B.sum()}/{len(A)} "
          f"(poz {(leak_A_in_B & (yA == 1)).sum()}, neg {(leak_A_in_B & (yA == 0)).sum()})")

    # etiket çakışması: örtüşen çiftlerde etiket farklı mı?
    trA = [(kmer_set(s), l) for s, l in zip(A["seq"], yA)]
    conflicts = 0
    for s, l in zip(B_u["seq"], yBu):
        k = kmer_set(s)
        for t, la in trA:
            if len(k & t) / max(1, len(k)) >= LEAK_T and la != l:
                conflicts += 1
                break
    print(f"Etiket çakışması (B dizisi, A'da farklı etiketli bir diziyle örtüşüyor): {conflicts}")

    rows = []
    for feat in ["Dinük(16)", "3-mer(64)"]:
        for mname in ["RF", "SVM"]:
            a = within_cv(FA[feat], yA, A["group"].values, mname)
            b = within_cv(FB[feat], yB, B["group"].values, mname)

            mA = make_model(mname).fit(FA[feat], yA)
            sB = score(mA, FBu[feat])
            mB = make_model(mname).fit(FBu[feat], yBu)
            sA = score(mB, FA[feat])

            def auc_ci(y, s, mask=None):
                if mask is not None:
                    y, s = y[mask], s[mask]
                if len(set(y)) < 2:
                    return "n/a"
                lo, hi = boot_ci(y, s)
                return f"{roc_auc_score(y, s):.3f} [{lo:.2f}-{hi:.2f}]"

            rows.append({
                "Özellik": feat, "Model": mname,
                "A iç CV (fold ort±SS)": f"{a[0]:.3f}±{a[1]:.3f}",
                "A iç CV pooled (10 tohum)": f"{a[2]:.3f}±{a[3]:.3f}",
                "B iç CV (fold ort±SS)": f"{b[0]:.3f}±{b[1]:.3f}",
                "B iç CV pooled (10 tohum)": f"{b[2]:.3f}±{b[3]:.3f}",
                "A→B": auc_ci(yBu, sB),
                "A→B sızıntısız": auc_ci(yBu, sB, ~leak_B_in_A),
                "B→A": auc_ci(yA, sA),
                "B→A (sadece Ath)": auc_ci(yA, sA, ath),
                "B→A sızıntısız": auc_ci(yA, sA, ~leak_A_in_B),
                "B→A sızıntısız+Ath": auc_ci(yA, sA, (~leak_A_in_B) & ath),
            })

    keep = ~leak_A_in_B
    print(f"\nB→A sızıntısız test: {(keep & (yA == 1)).sum()} poz (Ath: {(keep & (yA == 1) & ath).sum()}), "
          f"{(keep & (yA == 0)).sum()} neg (Ath: {(keep & (yA == 0) & ath).sum()})")
    print("A→B sızıntısız: B'nin tüm pozitifleri A ile örtüştüğü için hesaplanamaz (n/a).")

    res = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 20)
    print("\n=== İÇ CV (StratifiedGroupKFold, 5 kat) ===")
    print(res[["Özellik", "Model", "A iç CV (fold ort±SS)", "A iç CV pooled (10 tohum)",
               "B iç CV (fold ort±SS)", "B iç CV pooled (10 tohum)"]].to_string(index=False))
    print("\n=== ÇAPRAZ TEST (AUROC [%95 bootstrap GA]) ===")
    print(res[["Özellik", "Model", "A→B", "A→B sızıntısız", "B→A", "B→A (sadece Ath)",
               "B→A sızıntısız", "B→A sızıntısız+Ath"]].to_string(index=False))
    res.to_csv("cross_benchmark_results.csv", index=False)
    print("\nKaydedildi: cross_benchmark_results.csv")


if __name__ == "__main__":
    main()
