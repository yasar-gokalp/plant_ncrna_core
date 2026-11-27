"""
v2 ön kayıtlı kriterleri V2-1, V2-3, V2-4 (docs/kill_test_protocol.md, "v2 tasarımı"). V2-2 = c1_covariates.py
(KT_DESIGN=v2 ile). Önce: python run_matching_ensemble.py --design v2  (results/'a kopyalanmış olmalı).
  V2-1 Denge: her çekilişte katman eşleşmesi %100 (kovaryat denge p'leri raporlanır)
  V2-1b Kovaryat kısayolu: yalnız 4 eşleştirme kovaryatıyla (uzunluk, GC, ekzon, izoform) RF, aynı topluluk
        CV'sinde AUROC %95 GA'sı 0.5'i içerir (3/3). [Değişiklik 5: gerçek v2 koşmadan önce eklendi; katmanlı
        eşleştirme aday havuzunu daralttığı için len+GC kısayolunun geri gelmediği doğrulanmalı.]
  V2-3 Sinyal: Dinük RF topluluk AUROC alt %95 sınırı > 0.5 (id bazlı bootstrap, en kötü topluluk)
  V2-4 Kalibrasyon: Dinük RF domates ve biber konumu 3/3 toplulukta [-0.3, +0.3] içinde
Çalıştırma: KT_DESIGN=v2 python kill_tests/v2_criteria.py
"""
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

assert C.DESIGN == "v2", "Bu betik KT_DESIGN=v2 ile çalıştırılmalı"
import annotation_context as AC  # noqa: E402

ST = C.ST
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
C.validate_core(pos, pool)
pos_s = AC.add_strata(pos, AC.load_annotation())

# V2-1
bal = []
for e, seeds in C.ENS_SEEDS.items():
    for s in seeds:
        b = ST.draw_stratified(pos_s, pool, seed=s)[1]
        b["topluluk"], b["tohum"] = f"E{e}", s
        bal.append(b)
B = pd.DataFrame(bal)
B.to_csv(os.path.join(C.RES, "v2_balance.csv"), index=False)
print("V2-1 denge (30 çekiliş): katman eşleşmesi min "
      f"{B.katman_eşleşme.min():.3f} | kovaryat p min: " + " ".join(f"{c}={B[c].min():.2f}" for c in ST.COVS))
C.record("V2-1 Denge", B.katman_eşleşme.min() == 1.0,
         f"katman eşleşmesi min {B.katman_eşleşme.min():.3f}; kovaryat p min " +
         ", ".join(f"{c} {B[c].min():.2f}" for c in ST.COVS))

# V2-1b
cov_fn = lambda df: df[ST.COVS].values.astype(float)  # noqa: E731
folds = C.published_folds(pos)
res1b, ok1b = [], True
for e in C.ENS_SEEDS:
    o = C.ensemble_oof(pos, C.ensemble_draws(pos, pool, e), cov_fn, "RF", folds)
    a = roc_auc_score(o.y, o.s)
    lo, hi = C.boot_auc_ci(o.y, o.s, o.id)
    ok1b &= lo <= 0.5 <= hi
    res1b.append(f"{a:.3f} [{lo:.3f}, {hi:.3f}]")
print("V2-1b 4-kovaryat modeli AUROC: " + " | ".join(res1b))
C.record("V2-1b Kovaryat kısayolu", ok1b, "4 kovaryat RF AUROC " + " | ".join(res1b))

# V2-3
aucs, los, his = [], [], []
for e in C.ENS_SEEDS:
    o = C.cached_oof(pos, pool, "Dinük RF", e)
    aucs.append(roc_auc_score(o.y, o.s))
    lo, hi = C.boot_auc_ci(o.y, o.s, o.id)
    los.append(lo)
    his.append(hi)
print("V2-3 Dinük RF AUROC: " + " ".join(f"{a:.3f} [{l:.3f}, {h:.3f}]" for a, l, h in zip(aucs, los, his)))
C.record("V2-3 Sinyal", min(los) > 0.5,
         "Dinük RF AUROC " + " ".join(f"{a:.3f}" for a in aucs) + f"; en düşük alt GA {min(los):.3f}")

# V2-4
R2 = pd.read_csv(C.BASE_CSV, header=[0, 1], index_col=0)
kt = R2[("Dinük RF", "tomato konum")].astype(float)
kp = R2[("Dinük RF", "pepper konum")].astype(float)
ok4 = kt.between(-0.3, 0.3).all() and kp.between(-0.3, 0.3).all()
print("V2-4 konum domates: " + " ".join(f"{x:+.2f}" for x in kt) + " | biber: " + " ".join(f"{x:+.2f}" for x in kp))
C.record("V2-4 Kalibrasyon", ok4, "domates " + " ".join(f"{x:+.2f}" for x in kt) +
         "; biber " + " ".join(f"{x:+.2f}" for x in kp))
