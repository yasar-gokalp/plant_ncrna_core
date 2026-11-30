"""B-eşleşme takibi (denetim, 30 Kas 2026): V2-1b'nin v1 karşılığı. v1 negatifleri 4 kovaryatta eşleştirildi
ama SMD (b_smd_v1.csv) log uzunlukta çekilişlerin 14/30'unda > 0,1. Soru: yalnız 4 eşleştirme kovaryatıyla
(uzunluk, GC, ekzon, izoform) kurulan RF, v1 topluluk CV'sinde 0,5'ten ayrılıyor mu?
Kod v2_criteria.py V2-1b ile birebir aynı (aynı RF, fold, bootstrap); yalnız tasarım v1.
Bu ön kayıtlı bir test DEĞİLDİR; tanımlayıcı denetim kontrolüdür, summary.csv'ye yazmaz.
Kullanım: python kill_tests/audit/b_v1_covariate_shortcut.py"""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path[:0] = [ROOT, os.path.join(ROOT, "kill_tests")]
os.chdir(ROOT)

import pandas as pd  # noqa: E402

import _common as C  # noqa: E402

assert C.DESIGN == "v1"
ST = C.ST
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
folds = C.published_folds(pos)
cov_fn = lambda df: df[ST.COVS].values.astype(float)  # noqa: E731
rows = []
for e in C.ENS_SEEDS:
    o = C.ensemble_oof(pos, C.ensemble_draws(pos, pool, e), cov_fn, "RF", folds)
    from sklearn.metrics import roc_auc_score
    a = roc_auc_score(o.y, o.s)
    lo, hi = C.boot_auc_ci(o.y, o.s, o.id)
    rows.append({"topluluk": f"E{e}", "AUROC": round(a, 3), "GA alt": round(lo, 3), "GA üst": round(hi, 3),
                 "0.5 içinde": bool(lo <= 0.5 <= hi)})
T = pd.DataFrame(rows)
os.makedirs(os.path.join(ROOT, "results", "audit"), exist_ok=True)
T.to_csv(os.path.join(ROOT, "results", "audit", "b_v1_covariate_shortcut.csv"), index=False)
print("v1, yalnız 4 eşleştirme kovaryatı (V2-1b'nin v1 karşılığı):\n" + T.to_string(index=False))
print("Karşılaştırma: v1 Dinük RF topluluk AUROC 0.770 / 0.760 / 0.759; v2'de bu test 0.663–0.687 (kaldı)")
