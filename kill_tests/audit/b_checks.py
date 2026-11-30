"""B bloğu biyolojik anlam kontrolleri (denetim, 30 Kas 2026). Hiçbir sonuç dosyasını değiştirmez;
çıktılar results/audit/ altına tasarım önekiyle yazılır.
  B-biyotip : GFF'teki gen biyotipleri; pozitiflerin ve havuzun biyotip × bağlam dağılımı; pozitif "ncRNA"
              genlerinin GFF açıklamaları (snoRNA/miRNA öncülü vb. lncRNA olmayan karışmış mı?)
  B-bağlam  : 'bilinmiyor' sayısı; elle kontrol için tohumlu rastgele 20 lokus (10 poz, 10 neg) + ThaleMine linki
  B-eşleşme : pozitif vs topluluk negatifleri SMD (uzunluk, log uzunluk, GC, ekzon, izoform), her çekiliş
Kullanım: python kill_tests/audit/b_checks.py          (v1)
          KT_DESIGN=v2 python kill_tests/audit/b_checks.py"""
import os
import re
import sys
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path[:0] = [ROOT, os.path.join(ROOT, "kill_tests")]
os.chdir(ROOT)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import _common as C  # noqa: E402
import annotation_context as AC  # noqa: E402

OUT = os.path.join(ROOT, "results", "audit")
os.makedirs(OUT, exist_ok=True)
D = C.DESIGN
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
ann = AC.load_annotation()
G = ann["genes"]

print(f"===== TASARIM {D} | poz {len(pos)} | havuz {len(pool)} =====")
print("\n[B-biyotip] GFF gen biyotipleri:", dict(Counter(v[4] for v in G.values()).most_common()))
cp, cq = AC.genomic_context(pos.id, ann), AC.genomic_context(pool.id, ann)
print("\nPozitifler biyotip × bağlam:\n" + pd.crosstab(cp.biyotip, cp.bağlam, margins=True).to_string())
print("\nHavuz biyotip × bağlam:\n" + pd.crosstab(cq.biyotip, cq.bağlam, margins=True).to_string())
print(f"\n'bilinmiyor' bağlam: poz {int((cp.bağlam == 'bilinmiyor').sum())}, havuz {int((cq.bağlam == 'bilinmiyor').sum())}")

# GFF açıklamaları (pozitif genler)
gene_of = {t: ann["tx"][t][4] for t in pos.id if t in ann["tx"]}
want = set(gene_of.values())
desc = {}
with open(AC.GFF_PATH) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] not in ("gene", "ncRNA_gene"):
            continue
        m = re.search(r"ID=(?:gene:)?([^;]+)", p[8])
        if m and m.group(1) in want:
            d = re.search(r"description=([^;]+)", p[8])
            n = re.search(r"Name=([^;]+)", p[8])
            desc[m.group(1)] = ((n.group(1) if n else ""), (d.group(1) if d else ""))
rows = [{"id": t, "gen": g, "biyotip": G.get(g, ("",) * 5)[4], "ad": desc.get(g, ("", ""))[0],
         "açıklama": desc.get(g, ("", ""))[1][:90]} for t, g in gene_of.items()]
B = pd.DataFrame(rows).merge(cp[["id", "bağlam", "uzaklık"]], on="id")
B.to_csv(os.path.join(OUT, f"b_positive_annotation_{D}.csv"), index=False)
flag = B[B.açıklama.str.contains(r"sno|miR|MIR|micro|tRNA|rRNA|snRNA|SRP|7SL|ribosom|small nucle", case=False, regex=True)]
print(f"\nPozitiflerde lncRNA-dışı şüphesi taşıyan açıklama: {len(flag)}")
if len(flag):
    print(flag.to_string(index=False))
print("\nPozitif açıklama örnekleri (ilk 15):\n" + B.head(15).to_string(index=False))

# Elle kontrol için 20 lokus
rng = np.random.default_rng(2026)
negs = pd.concat([d for e in C.ENS_SEEDS for d in C.ensemble_draws(pos, pool, e)]).drop_duplicates("id")
cn = AC.genomic_context(negs.id, ann)
sel = pd.concat([cp.iloc[rng.choice(len(cp), 10, replace=False)].assign(etiket="poz"),
                 cn.iloc[rng.choice(len(cn), 10, replace=False)].assign(etiket="neg")])
pcs = [(g, v) for g, v in G.items() if v[4] == "protein_coding"]


def neighbours(t):
    c, s, e, st, g, b = ann["tx"][t]
    near = sorted(((0 if (v[1] <= e and v[2] >= s) else min(abs(v[1] - e), abs(s - v[2])), gg, v[3])
                   for gg, v in pcs if v[0] == c and gg != g))[:2]
    return "; ".join(f"{gg}({stt},{d}bp)" for d, gg, stt in near)


sel["koordinat"] = [f"{ann['tx'][t][0]}:{ann['tx'][t][1]}-{ann['tx'][t][2]}({ann['tx'][t][3]})" for t in sel.id]
sel["en yakın 2 kodlayan gen"] = [neighbours(t) for t in sel.id]
sel["ThaleMine"] = [f"https://bar.utoronto.ca/thalemine/portal.do?externalids={t.split('.')[0]}" for t in sel.id]
sel["ELLE: doğru mu? (E/H/?)"] = ""
cols = ["etiket", "id", "bağlam", "biyotip", "uzaklık", "koordinat", "en yakın 2 kodlayan gen", "ThaleMine",
        "ELLE: doğru mu? (E/H/?)"]
sel[cols].to_csv(os.path.join(OUT, f"b_context_manual20_{D}.csv"), index=False)
print("\n[B-bağlam] Elle kontrol listesi:\n" + sel[cols[:7]].to_string(index=False))

# SMD
covs = ["length", "gc", "exon_count", "isoform_count"]


def smd(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    s = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
    return 0.0 if s == 0 else (a.mean() - b.mean()) / s


R = []
for e in C.ENS_SEEDS:
    for i, d in enumerate(C.ensemble_draws(pos, pool, e)):
        r = {"topluluk": f"E{e}", "çekiliş": i}
        for c in covs:
            r[c] = smd(pos[c], d[c])
        r["log_length"] = smd(np.log10(pos.length), np.log10(d.length))
        R.append(r)
S = pd.DataFrame(R)
S.to_csv(os.path.join(OUT, f"b_smd_{D}.csv"), index=False)
cc = covs + ["log_length"]
print("\n[B-eşleşme] SMD (poz − neg), 30 çekiliş:")
print(pd.DataFrame({"ortalama": S[cc].mean(), "en kötü |SMD|": S[cc].abs().max(),
                    "|SMD|>0.1 çekiliş": (S[cc].abs() > 0.1).sum()}).round(3).to_string())
