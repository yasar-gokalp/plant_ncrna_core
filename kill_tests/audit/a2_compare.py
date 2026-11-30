"""A2 katı karşılaştırma: klonun kök dizinine yazılan sonuçlar ile izlenen results/ kopyaları.
Sütun/satır yapısı birebir aynı olmalı (kesişim alınmaz); NaN konumları da karşılaştırılır.
Kullanım: python a2_compare.py <klon_kökü>"""
import sys

import pandas as pd

FILES = ["matching_stability_results.csv", "matching_ensemble_results.csv", "matching_ensemble_v2_results.csv"]
root, ok = sys.argv[1], True
for f in FILES:
    try:
        new = pd.read_csv(f"{root}/{f}", header=[0, 1], index_col=0)
        old = pd.read_csv(f"{root}/results/{f}", header=[0, 1], index_col=0)
    except Exception as e:
        print(f"{f}: OKUNAMADI {e!r}")
        ok = False
        continue
    sc, si = list(old.columns) == list(new.columns), list(old.index) == list(new.index)
    if not (sc and si):
        print(f"{f}: YAPI FARKLI (sütun {sc}, satır {si}); eksik {set(old.columns) - set(new.columns)}; "
              f"fazla {set(new.columns) - set(old.columns)}")
        ok = False
        continue
    o = old.apply(pd.to_numeric, errors="coerce")
    n = new.apply(pd.to_numeric, errors="coerce")
    nan = int((o.isna() != n.isna()).sum().sum())
    d = (o - n).abs().max().max()
    same = d == 0 and nan == 0
    ok &= same
    print(f"{f}: maks |fark| = {d:.3g}, NaN uyumsuzluğu {nan} -> {'AYNI' if same else 'FARKLI'}")
print("A2:", "GEÇTİ" if ok else "KALDI")
