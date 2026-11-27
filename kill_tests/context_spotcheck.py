"""
context_spotcheck.py — annotation_context.py'nin bağlam sınıflandırmasını elle doğrulamak için liste.
Bulgu 5 (C1, C2, v2) bu sınıflandırmaya dayanıyor; bağımsız bir kaynakla (TAIR / Araport genom tarayıcısı)
karşılaştırılmadı. Bu betik her pozitif için bağlamı, biyotipi ve örtüştüğü protein kodlayan gen(ler)i
yazar. Antisense ve örtüşen sınıflarından birkaçını tarayıcıda kontrol edin.
Çıktı: results/kill_tests/context_spotcheck.csv
"""
import os

import _common as C
import numpy as np
import pandas as pd

import annotation_context as AC

cohort, pos = C.load_cohort()
ann = AC.load_annotation()
ctx = AC.genomic_context(pos.id, ann).set_index("id")
G = ann["genes"]
pc = [(g, c, s, e, st) for g, (c, s, e, st, b) in G.items() if b == "protein_coding"]
rows = []
for t in pos.id:
    if t not in ann["tx"]:
        rows.append({"id": t, "bağlam": "bilinmiyor"})
        continue
    c, s, e, st, g, b = ann["tx"][t]
    partners = [f"{pg}({'aynı' if pst == st else 'karşı'} iplik)" for pg, pc_, ps, pe, pst in pc
                if pc_ == c and pg != g and ps <= e and pe >= s]
    rows.append({"id": t, "kromozom": c, "başlangıç": s, "bitiş": e, "iplik": st,
                 "bağlam": ctx.loc[t, "bağlam"], "biyotip": ctx.loc[t, "biyotip"],
                 "örtüşen kodlayan gen": ", ".join(partners) or "—",
                 "en yakın kodlayan gene uzaklık": ctx.loc[t, "uzaklık"]})
R = pd.DataFrame(rows)
R.to_csv(os.path.join(C.RES, "context_spotcheck.csv"), index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 60)
for k in ("antisense", "örtüşen", "intronik"):
    sub = R[R.bağlam == k]
    print(f"\n=== {k} ({len(sub)}) ===")
    print(sub[["id", "kromozom", "başlangıç", "bitiş", "iplik", "biyotip", "örtüşen kodlayan gen"]].to_string(index=False))
ig = R[R.bağlam == "intergenik"].sort_values("en yakın kodlayan gene uzaklık")
print(f"\n=== intergenik ({len(ig)}); kodlayan gene en yakın 5 ===")
print(ig[["id", "kromozom", "başlangıç", "bitiş", "iplik", "en yakın kodlayan gene uzaklık"]].head(5).to_string(index=False))
print("\nTarayıcıda kontrol: https://www.arabidopsis.org/ (lokus arama) — antisense satırlarında örtüşen genin karşı"
      " iplikte, intergenik satırlarda yakında kodlayan gen olmadığını doğrulayın.")
