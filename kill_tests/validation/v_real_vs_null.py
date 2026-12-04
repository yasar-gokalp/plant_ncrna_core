"""
v_real_vs_null.py — Gerçek kohortu (84 EVLncRNAs pozitifi + 84 eşleşmiş Araport11 kontrolü), v_planted.py'deki
AYNI denetim fonksiyonuyla (audit) değerlendirir ve sonucu simülasyonların S0 null ve S3 dağılımlarının yanına koyar.
Aynı 10 tohum (20000+r) ile koşar; böylece gerçek sonuç da tek tohuma bağlı kalmaz.

Önce: python kill_tests/validation/v_planted.py   (results/validation/planted_raw.csv gerekir)
Çalıştırma: python kill_tests/validation/v_real_vs_null.py
Çıktı: results/validation/real_audit.csv, real_vs_null.md
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v_planted as V  # noqa: E402  (_common'ı da yükler: cwd = repo kökü)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

cohort, _ = V.C.load_cohort()
df = cohort[["id", "seq", "locus"] + V.COVS + ["label"]].reset_index(drop=True)
assert (df.label.values[:84] == 1).all() and (df.label.values[84:] == 0).all()

rows = [dict(V.audit(df, 20_000 + r, n_perm=50 if r == 0 else 0), seed=20_000 + r) for r in range(10)]
real = pd.DataFrame(rows)
real.to_csv(os.path.join(V.OUT, "real_audit.csv"), index=False)

raw = pd.read_csv(os.path.join(V.OUT, "planted_raw.csv"))
null = raw[raw.scenario == "S0 null"].dinuc_auc.values
med = real.dinuc_auc.median()
lines = [
    "# Gerçek kohort, simülasyonlarla aynı denetimden geçti",
    "",
    f"- Dinükleotid RF AUROC (10 tohum medyanı): {med:.3f} "
    f"(aralık {real.dinuc_auc.min():.3f}–{real.dinuc_auc.max():.3f})",
    f"- Alt %95 sınırı > 0.5 (V2-3) olan tohum oranı: {real.V2_3_signal.mean():.2f}",
    f"- Kovaryat modeli AUROC medyanı: {real.cov_auc.median():.3f}; C1 kısayol bayrağı oranı: "
    f"{real.C1_shortcut_flag.mean():.2f}",
    f"- B1 katmanlar arası aynı-lokus/homolog çift (medyan): {real.B1_cross_pairs.median():.0f}",
    f"- C4 permütasyon (tohum 20000, 50 permütasyon): {'GEÇTİ' if real.C4_pass.iloc[0] else 'KALDI'}",
    f"- S0 null dağılımı ({len(null)} tekrar): medyan {np.median(null):.3f}, en yüksek {null.max():.3f}; "
    f"gerçek medyanı aşan null tekrarı: {(null >= med).sum()}",
]
for b in (0.5, 1.0, 1.5):
    s = raw[raw.scenario == f"S3 gerçek sinyal b={b}"].dinuc_auc
    lines.append(f"- S3 b={b}: AUROC medyanı {s.median():.3f}")
open(os.path.join(V.OUT, "real_vs_null.md"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
