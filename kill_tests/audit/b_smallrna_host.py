"""B-biyoloji (denetim, 30 Kas 2026): pozitif "fonksiyonel lncRNA"lar küçük RNA öncülü mü?
Ensembl ile 20 lokus kontrolünde pozitif AT2G46192.1'in aynı iplikte 5 snoRNA geni taşıdığı görüldü; bağlam
tanımı yalnız protein kodlayan genlere baktığı için 'intergenik' sayılıyor. Bu betik her pozitifi ve her topluluk
negatifini, transkriptin EKZONLARIYLA örtüşen küçük RNA genleri (snoRNA, miRNA, tRNA, snRNA, rRNA) için tarar.
Ayrıca örtüşmenin model skoruyla ilişkisine bakar (yayımlanan Dinük RF topluluk OOF'u).
Kullanım: python kill_tests/audit/b_smallrna_host.py            (v1)
          KT_DESIGN=v2 python kill_tests/audit/b_smallrna_host.py"""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path[:0] = [ROOT, os.path.join(ROOT, "kill_tests")]
os.chdir(ROOT)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

import _common as C  # noqa: E402
import annotation_context as AC  # noqa: E402

SMALL = {"snoRNA", "miRNA", "tRNA", "snRNA", "rRNA"}
OUT = os.path.join(ROOT, "results", "audit")
os.makedirs(OUT, exist_ok=True)
D = C.DESIGN
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
ann = AC.load_annotation()
G, TX, EX = ann["genes"], ann["tx"], ann["exons"]

small = {}
for g, (c, s, e, st, b) in G.items():
    if b in SMALL:
        small.setdefault(c, []).append((s, e, st, g, b))


def hosted(t):
    if t not in TX:
        return []
    c, s, e, st, g, b = TX[t]
    exs = EX.get(t, [(s, e)])
    hits = []
    for (a, z, sst, gg, bb) in small.get(c, []):
        if gg == g or z < s or a > e:
            continue
        if any(a <= y and z >= x for (x, y) in exs):
            hits.append(f"{gg}:{bb}:{'aynı' if sst == st else 'karşı'}")
    return hits


negs = pd.concat([d for e in C.ENS_SEEDS for d in C.ensemble_draws(pos, pool, e)]).drop_duplicates("id")
rows = [{"id": t, "etiket": 1, "küçük RNA": ";".join(hosted(t))} for t in pos.id] + \
       [{"id": t, "etiket": 0, "küçük RNA": ";".join(hosted(t))} for t in negs.id]
H = pd.DataFrame(rows)
H["var"] = H["küçük RNA"] != ""
H["aynı iplik"] = H["küçük RNA"].str.contains("aynı")
H.to_csv(os.path.join(OUT, f"b_smallrna_host_{D}.csv"), index=False)

print(f"===== TASARIM {D} | poz {len(pos)} | topluluk negatifleri {len(negs)} =====")
for col in ["var", "aynı iplik"]:
    a, b = int(H[(H.etiket == 1)][col].sum()), int(H[(H.etiket == 0)][col].sum())
    odds, p = fisher_exact([[a, len(pos) - a], [b, len(negs) - b]])
    print(f"küçük RNA ekzon örtüşmesi ({col}): poz {a}/{len(pos)} (%{100*a/len(pos):.1f}) | "
          f"neg {b}/{len(negs)} (%{100*b/len(negs):.1f}) | Fisher p={p:.3g}")
from collections import Counter  # noqa: E402
for lab, name in [(1, "poz"), (0, "neg")]:
    cnt = Counter(x.split(":")[1] for s in H[H.etiket == lab]["küçük RNA"] if s for x in s.split(";"))
    print(f"  {name} biyotip sayımı: {dict(cnt)}")
print("\nKüçük RNA taşıyan pozitifler:\n" + H[(H.etiket == 1) & H["var"]][["id", "küçük RNA"]].to_string(index=False))

# skorla ilişki: taşıyıcılar çıkarılınca Dinük RF AUROC değişiyor mu?
host = set(H[H["var"]].id)
print("\nDinük RF topluluk AUROC: tam vs küçük RNA taşıyıcıları (poz+neg) çıkarılmış")
for e in C.ENS_SEEDS:
    o = C.cached_oof(pos, pool, "Dinük RF", e)
    k = ~o.id.isin(host)
    lo, hi = C.boot_auc_ci(o.y[k], o.s[k], o.id[k])
    print(f"  E{e}: tam {roc_auc_score(o.y, o.s):.3f} | temiz {roc_auc_score(o.y[k], o.s[k]):.3f} "
          f"[{lo:.3f}, {hi:.3f}] (çıkarılan {int((~k).sum())} satır)")
