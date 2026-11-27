"""
A6 — Özellik doğruluğu (protokol: Blok A).
Elle hesaplanmış kısa dizilerde dinükleotid (16) ve 3-mer (64) vektörü birebir aynı olmalı;
yalnız ACGT içeren dizilerde frekanslar toplamı = 1. Ayrıca sütun sırasının AA, AC, AG, ... olduğu doğrulanır.
Kriter: tüm kontroller birebir (tolerans 1e-12).
"""
import _common as C
import numpy as np
import pandas as pd

R = C.R
TOL = 1e-12
HAND = {
    # dizi: ({dinük: frekans}, {3-mer: frekans})  — elle sayıldı
    "AAAA": ({"AA": 3 / 3}, {"AAA": 2 / 2}),
    "ACGTACGT": ({"AC": 2 / 7, "CG": 2 / 7, "GT": 2 / 7, "TA": 1 / 7},
                 {"ACG": 2 / 6, "CGT": 2 / 6, "GTA": 1 / 6, "TAC": 1 / 6}),
    "GGCC": ({"GG": 1 / 3, "GC": 1 / 3, "CC": 1 / 3}, {"GGC": 1 / 2, "GCC": 1 / 2}),
    "TTGCA": ({"TT": 1 / 4, "TG": 1 / 4, "GC": 1 / 4, "CA": 1 / 4}, {"TTG": 1 / 3, "TGC": 1 / 3, "GCA": 1 / 3}),
}

ok = True
msgs = []
exp_k2 = [a + b for a in "ACGT" for b in "ACGT"]
if R.K2 != exp_k2 or len(R.K3) != 64 or R.K3[:4] != ["AAA", "AAC", "AAG", "AAT"]:
    ok = False
    msgs.append("sütun sırası beklenenden farklı")
print(f"Sütun sırası: K2[:5]={R.K2[:5]} K3[:5]={R.K3[:5]}")

F = R.features(pd.DataFrame({"seq": list(HAND)}))
for r, (seq, (d2, d3)) in enumerate(HAND.items()):
    for name, kmers, exp in (("Dinük(16)", R.K2, d2), ("3-mer(64)", R.K3, d3)):
        v = F[name][r]
        e = np.array([exp.get(m, 0.0) for m in kmers])
        diff = np.abs(v - e).max()
        s = v.sum()
        good = diff <= TOL and abs(s - 1) <= TOL
        ok &= good
        print(f"{seq:10s} {name:10s} maks fark {diff:.1e} | toplam {s:.12f} -> {'OK' if good else 'HATA'}")
        if not good:
            msgs.append(f"{seq} {name}")

# Rastgele uzun dizilerde toplam = 1 (yalnız ACGT)
rng = np.random.default_rng(0)
rs = ["".join(rng.choice(list("ACGT"), n)) for n in (13, 200, 1000, 5000)]
Fr = R.features(pd.DataFrame({"seq": rs}))
for name in ("Dinük(16)", "3-mer(64)"):
    dev = np.abs(Fr[name].sum(1) - 1).max()
    print(f"Rastgele diziler {name}: toplam-1 maks sapma {dev:.1e}")
    if dev > 1e-9:
        ok = False
        msgs.append(f"rastgele toplam {name}")

C.record("A6 Özellik doğruluğu", ok, "elle hesapla birebir, toplam=1" if ok else "; ".join(msgs))
