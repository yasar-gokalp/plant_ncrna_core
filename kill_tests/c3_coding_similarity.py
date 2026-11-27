"""
C3 — Kodlama benzerliği (protokol: Blok C, Z).
Her dizi için: en uzun ORF (ileri iplik, 3 çerçeve, ATG..stop; stop yoksa dizi sonuna kadar) ve Fickett
TESTCODE skoru (CPAT'taki tablo ve eşiklerle). Model skoru (yayımlanan topluluğun OOF skoru, id başına
ortalama) ile Spearman korelasyonu (tüm diziler; bilgi için sınıf içi de). Ardından ORF uzunluğu eşleşmiş
alt küme: her pozitife, aynı topluluğun test negatiflerinden en yakın ORF uzunluklu negatif iadesiz atanır
(rastgele sıra, tohum 42) ve AUROC hesaplanır.
Kriter (Dinük RF) — ÖZGÜN (protokol): |Spearman| < 0.3 (ORF ve Fickett, tüm diziler, en kötü topluluk)
  VE ORF-eşleşmiş alt kümede AUROC düşüşü <= 0.05 (3 topluluk ortalaması).
Değişiklik 2 ÖNERİSİ (gerçek veride koşmadan önce önerildi; kabulü kullanıcıya ait): tüm dizilerdeki ρ
  sınıf farkıyla karışır (yalnız etiketi bilen bir model de yüksek |ρ| verir) ve Fickett kendisi bir
  kompozisyon istatistiğidir. Önerilen kriter: SINIF İÇİ |ρ| < 0.3 (ORF ve Fickett; poz ve neg ayrı,
  en kötüsü) VE hem ORF- hem Fickett-eşleşmiş alt kümede AUROC düşüşü <= 0.05.
İki karar da summary.csv'ye ayrı satır olarak yazılır.
"""
import os

import _common as C
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

STOP = {"TAA", "TAG", "TGA"}


def longest_orf(s):
    best = 0
    for f in range(3):
        start = None
        for i in range(f, len(s) - 2, 3):
            c = s[i:i + 3]
            if start is None and c == "ATG":
                start = i
            elif start is not None and c in STOP:
                best = max(best, i + 3 - start)
                start = None
        if start is not None:
            best = max(best, len(s) - start - (len(s) - start) % 3)
    return best


POS_PROB = {"A": [0.94, 0.68, 0.84, 0.93, 0.58, 0.68, 0.45, 0.34, 0.20, 0.22],
            "C": [0.80, 0.70, 0.70, 0.81, 0.66, 0.48, 0.51, 0.33, 0.30, 0.23],
            "G": [0.90, 0.88, 0.74, 0.64, 0.53, 0.48, 0.27, 0.16, 0.08, 0.08],
            "T": [0.97, 0.97, 0.91, 0.68, 0.69, 0.44, 0.54, 0.20, 0.09, 0.09]}
POS_W = {"A": 0.26, "C": 0.18, "G": 0.31, "T": 0.33}
POS_PARA = [1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3, 1.2, 1.1, 0.0]
CON_PROB = {"A": [0.28, 0.49, 0.44, 0.55, 0.62, 0.49, 0.67, 0.65, 0.81, 0.21],
            "C": [0.82, 0.64, 0.51, 0.64, 0.59, 0.59, 0.43, 0.44, 0.39, 0.31],
            "G": [0.40, 0.54, 0.47, 0.64, 0.64, 0.73, 0.41, 0.41, 0.33, 0.29],
            "T": [0.28, 0.24, 0.39, 0.40, 0.55, 0.75, 0.56, 0.69, 0.51, 0.58]}
CON_W = {"A": 0.11, "C": 0.12, "G": 0.15, "T": 0.14}
CON_PARA = [0.33, 0.31, 0.29, 0.27, 0.25, 0.23, 0.21, 0.17, 0.0]


def fickett(s):
    if len(s) < 2:
        return 0.0
    total = 0.0
    for b in "ACGT":
        fr = [s[i::3].count(b) for i in range(3)]
        pv = max(fr) / (min(fr) + 1.0)
        cv = s.count(b) / len(s)
        total += next(POS_PROB[b][i] for i, v in enumerate(POS_PARA) if pv >= v) * POS_W[b]
        total += next(CON_PROB[b][i] for i, v in enumerate(CON_PARA) if cv >= v) * CON_W[b]
    return total


cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
seqs = dict(zip(pos.id, pos.seq))
for ds in ens.values():
    for d in ds:
        seqs.update(zip(d.id, d.seq))
orf = {t: longest_orf(s) for t, s in seqs.items()}
fk = {t: fickett(s) for t, s in seqs.items()}
P = pd.DataFrame({"id": list(seqs), "orf": [orf[t] for t in seqs], "fickett": [fk[t] for t in seqs]})
P["label"] = P.id.isin(set(pos.id)).astype(int)
print(P.groupby("label")[["orf", "fickett"]].median().rename(index={0: "neg medyan", 1: "poz medyan"}).to_string())

def matched_auc(g, col, seed=42):
    rng = np.random.default_rng(seed)
    pg, ng = g[g.y == 1], g[g.y == 0]
    avail = np.ones(len(ng), bool)
    pick = []
    for i in rng.permutation(len(pg)):
        d = np.abs(ng[col].values - pg[col].values[i]).astype(float)
        d[~avail] = np.inf
        j = int(np.argmin(d))
        avail[j] = False
        pick.append(j)
    mm = pd.concat([pg, ng.iloc[pick]])
    return roc_auc_score(mm.y, mm.s)


rows = []
for m in C.MODELS3:
    rho_o, rho_f, win, full, m_orf, m_fk = [], [], [], [], [], []
    for e in ens:
        o = C.cached_oof(pos, pool, m, e)
        g = o.groupby("id").agg(s=("s", "mean"), y=("y", "first")).reset_index()
        g["orf"], g["fk"] = g.id.map(orf), g.id.map(fk)
        rho_o.append(spearmanr(g.s, g.orf)[0])
        rho_f.append(spearmanr(g.s, g.fk)[0])
        win.append(max(abs(spearmanr(g[g.y == c].s, g[g.y == c][col])[0]) for c in (0, 1) for col in ("orf", "fk")))
        full.append(roc_auc_score(o.y, o.s))
        m_orf.append(matched_auc(g, "orf"))
        m_fk.append(matched_auc(g, "fk"))
    rows.append({"Model": m, "ρ ORF (tüm)": " ".join(f"{x:+.2f}" for x in rho_o),
                 "ρ Fickett (tüm)": " ".join(f"{x:+.2f}" for x in rho_f),
                 "maks |ρ| tüm": round(max(map(abs, rho_o + rho_f)), 3),
                 "maks |ρ| sınıf içi": round(max(win), 3), "_win_raw": max(win), "_all_raw": max(map(abs, rho_o + rho_f)),
                 "tam AUROC": round(np.mean(full), 3),
                 "ORF-eşl.": round(np.mean(m_orf), 3), "düşüş ORF": round(np.mean(full) - np.mean(m_orf), 3),
                 "Fickett-eşl.": round(np.mean(m_fk), 3), "düşüş Fickett": round(np.mean(full) - np.mean(m_fk), 3)})
res = pd.DataFrame(rows)
raw = res[["Model", "_win_raw", "_all_raw"]].set_index("Model")
res = res.drop(columns=["_win_raw", "_all_raw"])
res.to_csv(os.path.join(C.RES, "c3_coding_similarity.csv"), index=False)
P.to_csv(os.path.join(C.RES, "c3_orf_fickett.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + res.to_string(index=False))
d = res[res.Model == "Dinük RF"].iloc[0]
# Karar HAM (yuvarlanmamış) değerle verilir
w_raw, a_raw = raw.loc["Dinük RF", "_win_raw"], raw.loc["Dinük RF", "_all_raw"]
print(f"Ham değerler (Dinük RF): maks sınıf içi |ρ| = {w_raw:.6f} | maks tüm |ρ| = {a_raw:.6f}")
ok1 = a_raw < 0.3 and d["düşüş ORF"] <= 0.05
ok2 = w_raw < 0.3 and d["düşüş ORF"] <= 0.05 and d["düşüş Fickett"] <= 0.05
C.record("C3 Kodlama benzerliği (özgün kriter)", ok1,
         f"Dinük RF maks |ρ| tüm diziler {d['maks |ρ| tüm']:.2f} (ORF {d['ρ ORF (tüm)']}; Fickett {d['ρ Fickett (tüm)']}); "
         f"ORF-eşleşmiş düşüş {d['düşüş ORF']:+.3f}")
C.record("C3 Kodlama benzerliği (değişiklik 2, geçerli)", ok2,
         f"Dinük RF maks sınıf içi |ρ| {w_raw:.4f} (ham); düşüş ORF {d['düşüş ORF']:+.3f}, "
         f"Fickett {d['düşüş Fickett']:+.3f}")
