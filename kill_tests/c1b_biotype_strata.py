"""
C1b — C1 takibi: biyotip katmanları (protokol: C1 metni "kısayol adayı varsa ayrıca incelenir";
bağlamı C2 inceledi, biyotip hiçbir testte incelenmedi). Kriter C1 sonucu görüldükten sonra ama BU TEST
koşmadan önce, C2 ile aynı mantıkla sabitlendi (protokol değişikliği 3):
  Dinük RF için, en az 15 poz ve 15 neg içeren her katmanda AUROC alt %95 sınırı > 0.5 (en kötü topluluk).
Katmanlar: biyotip = ncRNA; biyotip = lncRNA; intergenik ∩ ncRNA.
Ayrıca (bilgi): negatif havuzun bağlam × biyotip dağılımı -> bağlam+biyotip eşleşmeli yeniden çekilişin
mümkün olup olmadığı (pozitif sayısına karşı uygun aday sayısı).
"""
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

MIN_N = 15
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
ann = C.load_annotation()
ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
allneg = pd.concat([d for ds in ens.values() for d in ds]).drop_duplicates("id")
ctx = C.genomic_context(pd.concat([pos.id, allneg.id]).unique(), ann).set_index("id")
bio, cx = ctx.biyotip.to_dict(), ctx.bağlam.to_dict()
STRATA = {"biyotip=ncRNA": lambda t: bio.get(t) == "ncRNA",
          "biyotip=lncRNA": lambda t: bio.get(t) == "lncRNA",
          "intergenik ∩ ncRNA": lambda t: bio.get(t) == "ncRNA" and cx.get(t) == "intergenik"}
rows, ok = [], True
for m in C.MODELS3:
    for name, f in STRATA.items():
        aucs, los, ns = [], [], []
        for e in ens:
            o = C.cached_oof(pos, pool, m, e)
            s = o[o.id.map(f)]
            npos, nneg = int(s.y.sum()), int((s.y == 0).sum())
            ns.append(f"{npos}/{nneg}")
            if npos < MIN_N or nneg < MIN_N:
                aucs.append(np.nan)
                los.append(np.nan)
                continue
            aucs.append(roc_auc_score(s.y, s.s))
            los.append(C.boot_auc_ci(s.y, s.s, s.id)[0])
        enough = not np.all(np.isnan(los))
        lo = np.nanmin(los) if enough else np.nan
        if m == "Dinük RF" and enough:
            ok &= lo > 0.5
        rows.append({"Model": m, "katman": name, "n poz/neg (E0)": ns[0],
                     "AUROC (3 top.)": " ".join("—" if np.isnan(x) else f"{x:.3f}" for x in aucs),
                     "en düşük alt GA": "yetersiz n" if not enough else round(lo, 3)})
res = pd.DataFrame(rows)
res.to_csv(os.path.join(C.RES, "c1b_biotype_strata.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + res.to_string(index=False))

# --- bilgi: havuzun bağlam × biyotip dağılımı (yeniden eşleştirme fizibilitesi) ---
pc = C.genomic_context(pool.id, ann)
pp = C.genomic_context(pos.id, ann)
print("\nNegatif HAVUZ (3679 lokus) bağlam × biyotip:\n" + pd.crosstab(pc.bağlam, pc.biyotip).to_string())
print("\nPozitifler bağlam × biyotip:\n" + pd.crosstab(pp.bağlam, pp.biyotip).to_string())
pd.crosstab(pc.bağlam, pc.biyotip).to_csv(os.path.join(C.RES, "c1b_pool_context_biotype.csv"))
d = res[res.Model == "Dinük RF"]
C.record("C1b Biyotip katmanları", ok, "; ".join(f"{r['katman']}: {r['AUROC (3 top.)']} (alt GA {r['en düşük alt GA']}, "
                                                   f"n {r['n poz/neg (E0)']})" for _, r in d.iterrows()))
