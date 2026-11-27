"""
C1 — Geniş kovaryat modeli (protokol: Blok C, Z).
Yalnız dizi DIŞI özelliklerle aynı topluluk hattı (3 topluluk, yayımlanan çekilişler ve fold'lar) çalıştırılır:
  kromozom, iplik, en yakın protein kodlayan gene uzaklık (log10), kodlayan genle örtüşme/yakınlık
  (bağlam ≠ intergenik), lokus numarasının 0 ile bitmesi (eski TAIR döneminden lokus vekili: sonradan
  eklenen lokuslar ara numara alır, ör. AT2G31585), gen biyotipi (kategorik), ekzon ve izoform sayısı.
Kriter: AUROC %95 GA 0.5'i içerir (3 toplulukta da). Ek olarak her kovaryatın tek başına AUROC'u
(poz vs tüm negatifler, yöne bakılmaksızın max(a, 1-a); kategorikte her kategori göstergesinin en iyisi)
raporlanır; >= 0.65 olanlar kısayol adayı olarak işaretlenir (C2–C3'te ayrıca incelenir).
"""
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
ann = C.load_annotation()
ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
allneg = pd.concat([d for ds in ens.values() for d in ds]).drop_duplicates("id")
items = pd.concat([pos, allneg], ignore_index=True)[["id", "locus", "exon_count", "isoform_count", "label"]]
ctx = C.genomic_context(items.id, ann).set_index("id")
miss = (ctx.bağlam == "bilinmiyor").sum()
if miss:
    print(f"UYARI: GFF'te bulunamayan {miss} transkript (kovaryatları eksik değerle kodlandı)")
items = items.join(ctx, on="id")
items["loc_end0"] = items.locus.astype(str).str[-1].eq("0").astype(int)
items["yakın_kodlayan"] = (items.bağlam != "intergenik").astype(int)
items["log_uzaklık"] = np.log10(items.uzaklık.fillna(1e7) + 1)
items["krom"] = items.kromozom.map({"1": 1, "2": 2, "3": 3, "4": 4, "5": 5, "Mt": 6, "Pt": 7}).fillna(0)
items["iplik_n"] = (items.iplik == "+").astype(int)
bio_cats = sorted(items.biyotip.astype(str).unique())
for b in bio_cats:
    items[f"bio_{b}"] = (items.biyotip.astype(str) == b).astype(int)
COLS = ["krom", "iplik_n", "log_uzaklık", "yakın_kodlayan", "loc_end0", "exon_count", "isoform_count"] + \
       [f"bio_{b}" for b in bio_cats]
M = items.drop_duplicates("id").set_index("id")[COLS].astype(float)


def feat_fn(df):
    return M.loc[df.id.values].values


print("\nTek kovaryat AUROC (poz vs tüm negatifler):")
y = items.drop_duplicates("id").label.values
U = items.drop_duplicates("id").reset_index(drop=True)
uni = []
for col in ["krom", "iplik_n", "log_uzaklık", "yakın_kodlayan", "loc_end0", "exon_count", "isoform_count"]:
    a = roc_auc_score(y, U[col])
    uni.append((col, max(a, 1 - a)))
bests = [(b, max(roc_auc_score(y, U[f"bio_{b}"]), 1 - roc_auc_score(y, U[f"bio_{b}"]))) for b in bio_cats
         if U[f"bio_{b}"].nunique() > 1]
if bests:
    uni.append(("biyotip(" + max(bests, key=lambda x: x[1])[0] + ")", max(x[1] for x in bests)))
for col, a in uni:
    print(f"  {col:28s} {a:.3f}{'  <-- kısayol adayı (>=0.65)' if a >= 0.65 else ''}")
print("\nBağlam / biyotip dağılımı (poz | neg):")
print(pd.crosstab(U.bağlam, U.label).rename(columns={0: "neg", 1: "poz"}).to_string())
print(pd.crosstab(U.biyotip, U.label).rename(columns={0: "neg", 1: "poz"}).to_string())

rows, ok = [], True
folds = C.published_folds(pos)
for e, draws in ens.items():
    o = C.ensemble_oof(pos, draws, feat_fn, "RF", folds)
    a = roc_auc_score(o.y, o.s)
    lo, hi = C.boot_auc_ci(o.y, o.s, o.id)
    inside = lo <= 0.5 <= hi
    ok &= inside
    rows.append({"topluluk": f"E{e}", "AUROC": round(a, 3), "GA": f"[{lo:.3f}, {hi:.3f}]", "0.5 içinde": inside})
    print(f"E{e}: kovaryat-yalnız AUROC {a:.3f} [{lo:.3f}, {hi:.3f}]", flush=True)
R_ = pd.DataFrame(rows)
R_.to_csv(os.path.join(C.RES, "c1_covariates.csv"), index=False)
U.to_csv(os.path.join(C.RES, "c1_item_covariates.csv"), index=False)
flags = [c for c, a in uni if a >= 0.65]
C.record("C1 Geniş kovaryat", ok,
         f"AUROC {' '.join(R_.AUROC.astype(str))}; GA'lar {'0.5 içeriyor' if ok else '0.5 içermiyor'}; "
         f"kısayol adayı: {', '.join(flags) if flags else 'yok'}")
