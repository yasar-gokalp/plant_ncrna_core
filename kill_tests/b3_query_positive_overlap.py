"""
B3 — Sorgu setlerinde pozitif (protokol: Blok B).
4 türün RefSeq lncRNA sorguları ile 84 Set B pozitifi arasında 12-mer containment >= 0.5 (iki yönlü).
Aşama 1: boru hattının 'bilinen fonksiyonel' filtresinden sonra (>=200 nt, Set A poz + EVLncRNAs çıkarılmış).
Aşama 2: skorlanan küme — boru hattı ayrıca eğitim dizisine >=%50 gömülü sorguları (sorgu->eğitim yönü)
         çıkarır; kalan çiftler pozitifin sorguya gömülü olduğu (pozitif->sorgu) durumlardır.
Kriter: Aşama 2'de (gerçekten skorlanan küme) 0 eşleşme. Aşama 1 bilgi için raporlanır.
"""
import os

import _common as C
import pandas as pd

R = C.R
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
Q = C.load_queries(pool)

rows, ok = [], True
for sp, q in Q.items():
    seqs = list(pos.seq) + list(q.seq)
    KS, SH = C.shared_kmers(seqs)
    npos = len(pos)
    for qi in range(len(q)):
        i = npos + qi
        for j, c in SH[i].items():
            if j < npos:
                q_in_p = c / max(1, len(KS[i]))
                p_in_q = c / max(1, len(KS[j]))
                if max(q_in_p, p_in_q) >= C.LEAK_T:
                    rows.append({"tür": sp, "sorgu": q.id[qi], "pozitif": pos.id[j],
                                 "sorgu->poz": round(q_in_p, 3), "poz->sorgu": round(p_in_q, 3),
                                 "skorlanıyor": q_in_p < C.LEAK_T})
H = pd.DataFrame(rows, columns=["tür", "sorgu", "pozitif", "sorgu->poz", "poz->sorgu", "skorlanıyor"])
H.to_csv(os.path.join(C.RES, "b3_query_positive_overlap.csv"), index=False)
for sp in Q:
    h = H[H["tür"] == sp]
    print(f"{sp:7s}: aşama 1 {h.sorgu.nunique()} sorgu | aşama 2 (skorlanan) {h[h['skorlanıyor'].astype(bool)].sorgu.nunique()} sorgu")
if len(H):
    print(H.head(20).to_string(index=False))
n2 = H[H["skorlanıyor"].astype(bool)].sorgu.nunique() if len(H) else 0
ok = n2 == 0
C.record("B3 Sorgu setlerinde pozitif", ok,
         f"skorlanan kümede {n2} eşleşme (aşama 1: {H.sorgu.nunique() if len(H) else 0})")
