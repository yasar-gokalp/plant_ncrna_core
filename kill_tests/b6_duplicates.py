"""
B6 — Yinelenen dizi (protokol: Blok B).
Pozitifler + yayımlanan analizlerde kullanılan TÜM negatifler (orig kohort, 3×10 topluluk çekilişi,
10 stabilite çekilişi; id'ye göre tekil) içinde:
  (i) farklı id ama birebir aynı dizi, (ii) bir dizinin diğerinin içinde tamamen yer alması (alt dizi).
Kategoriler: poz-poz, poz-neg, neg-neg.
Kriter: hepsi 0.
"""
import os

import _common as C
import pandas as pd

R, ST = C.R, C.ST
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
dfs = [cohort] + [d for e in C.ENS_SEEDS for d in C.ensemble_draws(pos, pool, e)] + \
      [ST.draw(pos, pool, seed=s)[0] for s in C.STAB_SEEDS]
U = {}
for df in dfs:
    for t, s, l in zip(df.id, df.seq, df.label):
        U.setdefault(t, (s, int(l)))
ids = list(U)
seqs = [U[t][0] for t in ids]
lab = [U[t][1] for t in ids]
print(f"{len(ids)} benzersiz id ({sum(lab)} poz, {len(ids) - sum(lab)} neg)", flush=True)
KS, SH = C.shared_kmers(seqs)

rows = []
for i in range(len(ids)):
    for j, c in SH[i].items():
        if j <= i:
            continue
        a, b = (i, j) if len(seqs[i]) <= len(seqs[j]) else (j, i)
        if c < len(KS[a]):          # kısa dizinin tüm 12-mer'leri ortak değilse alt dizi olamaz
            continue
        if seqs[a] == seqs[b]:
            kind = "birebir"
        elif seqs[a] in seqs[b]:
            kind = "alt dizi"
        else:
            continue
        cat = "-".join(sorted(["poz" if lab[a] else "neg", "poz" if lab[b] else "neg"], reverse=True))
        rows.append({"tip": kind, "kategori": cat, "kısa": ids[a], "uzun": ids[b],
                     "uzunluk": f"{len(seqs[a])}/{len(seqs[b])}"})
H = pd.DataFrame(rows, columns=["tip", "kategori", "kısa", "uzun", "uzunluk"])
H.to_csv(os.path.join(C.RES, "b6_duplicates.csv"), index=False)
print(H.groupby(["tip", "kategori"]).size().to_string() if len(H) else "Yinelenen/alt dizi: 0")
if len(H):
    print(H.head(20).to_string(index=False))
C.record("B6 Yinelenen dizi", len(H) == 0, f"{len(H)} çift" + ("" if not len(H) else
         " (" + ", ".join(f"{k[0]} {k[1]}: {v}" for k, v in H.groupby(['tip', 'kategori']).size().items()) + ")"))
