"""
IV — Artımlı değer testi (docs/kill_test_protocol.md, Değişiklik 6; IV koşmadan önce sabitlendi).
Soru: dizi kompozisyonu, bilinen karıştırıcıların üstüne bilgi ekliyor mu?
  Model A (karıştırıcılar): uzunluk, GC, ekzon, izoform, bağlam (intergenik/antisense/genik one-hot),
                           biyotip (ncRNA göstergesi), en yakın protein kodlayan gene log10 uzaklık
  Model B: A + dinükleotid frekansları (16)
Aynı RF (n=100, derinlik 4, tohum 42), aynı v1 çekilişleri (5000+), aynı yayımlanan fold'lar; satırlar
birebir eşleşik -> ΔAUROC = B − A için eşleştirilmiş id bazlı bootstrap (2000).
Kriter: ΔAUROC %95 GA alt sınırı > 0, 3/3 toplulukta. 3-mer (64) ile aynı karşılaştırma bilgi için.
Çalıştırma: python kill_tests/iv_incremental_value.py   (KT_DESIGN=v1, varsayılan)
"""
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

assert C.DESIGN == "v1", "IV, v1 çekilişleriyle tanımlandı (KT_DESIGN=v1)"
R, ST = C.R, C.ST
N_BOOT = 2000

cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
ann = C.load_annotation()
ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
allneg = pd.concat([d for ds in ens.values() for d in ds]).drop_duplicates("id")
items = pd.concat([pos, allneg], ignore_index=True).drop_duplicates("id")
ctx = C.genomic_context(items.id, ann).set_index("id")
grp = ctx.bağlam.map({"intergenik": "intergenik", "antisense": "antisense", "örtüşen": "genik", "intronik": "genik"})
COV = pd.DataFrame({
    "length": items.set_index("id").length, "gc": items.set_index("id").gc,
    "exon_count": items.set_index("id").exon_count, "isoform_count": items.set_index("id").isoform_count,
    "ctx_intergenik": (grp == "intergenik").astype(float), "ctx_antisense": (grp == "antisense").astype(float),
    "ctx_genik": (grp == "genik").astype(float), "bio_ncRNA": (ctx.biyotip == "ncRNA").astype(float),
    "log_dist": np.log10(ctx.uzaklık.fillna(1e7) + 1)}).astype(float)
assert COV.notna().all().all(), "kovaryatlarda eksik değer"
SEQ = dict(zip(items.id, items.seq))
KF = {name: dict(zip(items.id, R.features(items)[name])) for name in ("Dinük(16)", "3-mer(64)")}


def fA(df):
    return COV.loc[df.id.values].values


def fB(name):
    return lambda df: np.hstack([COV.loc[df.id.values].values, np.array([KF[name][t] for t in df.id])])


def paired_boot(y, sa, sb, ids, seed=42):
    rng = np.random.default_rng(seed)
    gs = np.unique(ids)
    mem = {g: np.where(ids == g)[0] for g in gs}
    d = []
    for _ in range(N_BOOT):
        idx = np.concatenate([mem[g] for g in rng.choice(gs, len(gs))])
        if len(set(y[idx])) == 2:
            d.append(roc_auc_score(y[idx], sb[idx]) - roc_auc_score(y[idx], sa[idx]))
    return np.percentile(d, [2.5, 97.5])


folds = C.published_folds(pos)
rows = []
for name in ("Dinük(16)", "3-mer(64)"):
    for e, draws in ens.items():
        oa = C.ensemble_oof(pos, draws, fA, "RF", folds)
        ob = C.ensemble_oof(pos, draws, fB(name), "RF", folds)
        assert (oa.id.values == ob.id.values).all() and (oa.y.values == ob.y.values).all(), "satırlar eşleşik değil"
        a, b = roc_auc_score(oa.y, oa.s), roc_auc_score(ob.y, ob.s)
        lo, hi = paired_boot(oa.y.values, oa.s.values, ob.s.values, oa.id.values)
        rows.append({"özellik": name, "topluluk": f"E{e}", "A (karıştırıcılar)": round(a, 3),
                     "B (A + dizi)": round(b, 3), "ΔAUROC": round(b - a, 3), "%95 GA": f"[{lo:+.3f}, {hi:+.3f}]",
                     "alt": lo})
        print(f"{name} E{e}: A {a:.3f} | B {b:.3f} | Δ {b - a:+.3f} [{lo:+.3f}, {hi:+.3f}]", flush=True)
res = pd.DataFrame(rows)
res.drop(columns="alt").to_csv(os.path.join(C.RES, "iv_incremental_value.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + res.drop(columns="alt").to_string(index=False))
d = res[res.özellik == "Dinük(16)"]
ok = (d.alt > 0).all()
C.record("IV Artımlı değer (dinükleotid)", ok,
         "A " + " ".join(d["A (karıştırıcılar)"].astype(str)) + " | B " + " ".join(d["B (A + dizi)"].astype(str)) +
         " | Δ " + " ".join(f"{x:+.3f}" for x in d.ΔAUROC) + f"; en düşük alt GA {d.alt.min():+.3f}")
