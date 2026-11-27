"""
C2 — Genomik bağlam (protokol: Blok C, ÖLÜMCÜL).
Her dizi GFF'ten örtüşen / antisense / intronik / intergenik olarak sınıflanır (tanım: _common.genomic_context).
Pozitif–negatif dağılımı karşılaştırılır (ki-kare 2×k; intergenik vs diğer için Fisher). Ardından yayımlanan
topluluğun OOF skorlarıyla AUROC YALNIZ intergenik dizilerde hesaplanır.
Kriter (Dinük RF): intergenik alt kümede alt %95 sınır > 0.5 (en kötü topluluk) VE tam setten düşüş
<= 0.08 (3 topluluk ortalaması). Diğer modeller raporlanır.
"""
import os

import _common as C
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact
from sklearn.metrics import roc_auc_score

cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
ann = C.load_annotation()
ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
allneg = pd.concat([d for ds in ens.values() for d in ds]).drop_duplicates("id")
U = pd.concat([pos[["id", "label"]], allneg[["id", "label"]]], ignore_index=True)
ctx = C.genomic_context(U.id, ann).set_index("id")
U = U.join(ctx, on="id")
tab = pd.crosstab(U.bağlam, U.label).rename(columns={0: "neg", 1: "poz"})
print("Bağlam dağılımı:\n" + tab.assign(**{"poz %": (100 * tab.poz / tab.poz.sum()).round(1),
                                          "neg %": (100 * tab.neg / tab.neg.sum()).round(1)}).to_string())
chi = chi2_contingency(tab.values)
ig = U.bağlam == "intergenik"
odds, pf = fisher_exact([[int((ig & (U.label == 1)).sum()), int((~ig & (U.label == 1)).sum())],
                         [int((ig & (U.label == 0)).sum()), int((~ig & (U.label == 0)).sum())]])
print(f"Ki-kare p = {chi.pvalue:.3g} | intergenik vs diğer: OR {odds:.2f}, Fisher p = {pf:.3g}")
cmap = ctx.bağlam.to_dict()

rows = []
for m in C.MODELS3:
    full, sub, los = [], [], []
    for e in ens:
        o = C.cached_oof(pos, pool, m, e)
        o["bağlam"] = o.id.map(cmap)
        s = o[o.bağlam == "intergenik"]
        full.append(roc_auc_score(o.y, o.s))
        if s.y.nunique() < 2:
            sub.append(np.nan)
            los.append(np.nan)
            continue
        sub.append(roc_auc_score(s.y, s.s))
        los.append(C.boot_auc_ci(s.y, s.s, s.id)[0])
        npos, nneg = int(s.y.sum()), int((s.y == 0).sum())
    rows.append({"Model": m, "tam AUROC (ort)": round(np.mean(full), 3),
                 "intergenik AUROC": " ".join(f"{x:.3f}" for x in sub),
                 "düşüş (ort)": round(np.mean(full) - np.nanmean(sub), 3),
                 "en düşük alt GA": round(np.nanmin(los), 3), "n poz/neg (intergenik, son top.)": f"{npos}/{nneg}"})
res = pd.DataFrame(rows)
res.to_csv(os.path.join(C.RES, "c2_genomic_context.csv"), index=False)
tab.to_csv(os.path.join(C.RES, "c2_context_table.csv"))
pd.set_option("display.width", 250)
print("\n" + res.to_string(index=False))
d = res[res.Model == "Dinük RF"].iloc[0]
ok = d["en düşük alt GA"] > 0.5 and d["düşüş (ort)"] <= 0.08
C.record("C2 Genomik bağlam", ok,
         f"intergenik poz %{100 * (ig & (U.label == 1)).sum() / (U.label == 1).sum():.0f} vs neg "
         f"%{100 * (ig & (U.label == 0)).sum() / (U.label == 0).sum():.0f} (Fisher p={pf:.2g}); Dinük RF intergenik "
         f"AUROC {d['intergenik AUROC']}, düşüş {d['düşüş (ort)']:+.3f}, alt GA {d['en düşük alt GA']:.3f}")
