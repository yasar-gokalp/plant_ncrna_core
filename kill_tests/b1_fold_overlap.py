"""
B1 — Fold içi örtüşme (protokol: Blok B, ÖLÜMCÜL).
Yayımlanan üç değerlendirme şemasının her fold'unda ve her çekilişinde, eğitim ile test arasında:
  (i) aynı AGI lokusu, (ii) 12-mer containment >= 0.5 olan dizi çifti
sayılır. Containment iki yönlü maksimum alınır (kısa dizinin uzun diziye gömülmesi de yakalanır;
repodaki leaked_mask'tan daha katı).
Şemalar:
  - topluluk: run_matching_ensemble.ensemble_folds (betiğin kendisi çağrılır) (3 topluluk × 10 çekiliş × 5 fold)
  - stabilite: run_matching_stability.evaluate (10 çekiliş, StratifiedGroupKFold, tohum 42)
  - orig: eşleştirilmiş kohort, utils.merged_groups (Set B iç CV; betiğin kendisi çağrılır)
Kriter: tüm şemalarda 0 lokus, 0 çift.
"""
import os

import _common as C
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

import run_matching_ensemble as ME

R, ST = C.R, C.ST
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
n = len(pos)

ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
stab = [ST.draw(pos, pool, seed=s)[0] for s in C.STAB_SEEDS]

# evren: tüm id -> (seq, locus)
U = {}
for df in [cohort] + [d for ds in ens.values() for d in ds] + stab:
    for t, s, l in zip(df.id, df.seq, df.locus):
        U.setdefault(t, (s, l))
ids = list(U)
IDX = {t: i for i, t in enumerate(ids)}
print(f"Evren: {len(ids)} benzersiz transkript; 12-mer indeksi kuruluyor...", flush=True)
KS, SH = C.shared_kmers([U[t][0] for t in ids])


def check(label, tr, te, hits):
    trset = set(tr)
    tr_loc = {U[t][1] for t in trset}
    for t in set(te):
        if U[t][1] in tr_loc:
            hits.append({"şema": label, "tür": "lokus", "test": t, "eğitim": U[t][1], "değer": 1.0})
        i = IDX[t]
        for j, c in SH[i].items():
            u = ids[j]
            if u in trset:
                v = C.containment(c, KS[i], KS[j])
                if v >= C.LEAK_T:
                    hits.append({"şema": label, "tür": "12-mer", "test": t, "eğitim": u, "değer": round(v, 3)})


hits, n_checks = [], {}
# topluluk
for e, draws in ens.items():
    for k, (tr_i, te_i) in enumerate(ME.ensemble_folds(pos)):   # yayımlanan kodun fold'u
        te_neg = sorted({d.id.iloc[i] for d in draws for i in te_i})
        te = list(pos.id.iloc[te_i]) + te_neg
        bad = set(te_neg)
        for di, d in enumerate(draws):
            keep = [i for i in tr_i if d.id.iloc[i] not in bad]
            tr = list(pos.id.iloc[tr_i]) + list(d.id.iloc[keep])
            check(f"topluluk E{e}", tr, te, hits)
            n_checks["topluluk"] = n_checks.get("topluluk", 0) + 1
# stabilite
for si, neg in enumerate(stab):
    df = pd.concat([pos.assign(group=range(n)), neg.assign(group=range(n))], ignore_index=True)
    for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=42).split(np.zeros((len(df), 1)), df.label, df.group):
        check(f"stabilite s{si}", df.id.iloc[tr], df.id.iloc[te], hits)
        n_checks["stabilite"] = n_checks.get("stabilite", 0) + 1
# orig
g = R.merged_groups(cohort, n_pairs=len(cohort) // 2)
for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=42).split(np.zeros((len(cohort), 1)), cohort.label, g):
    check("orig", cohort.id.iloc[tr], cohort.id.iloc[te], hits)
    n_checks["orig"] = n_checks.get("orig", 0) + 1

H = pd.DataFrame(hits, columns=["şema", "tür", "test", "eğitim", "değer"])
H.to_csv(os.path.join(C.RES, "b1_fold_overlap_hits.csv"), index=False)
for sch, nc in n_checks.items():
    h = H[H.şema.str.startswith(sch)]
    print(f"{sch:10s}: {nc} fold×çekiliş kontrolü | lokus {int((h.tür == 'lokus').sum())} | "
          f"12-mer çift {int((h.tür == '12-mer').sum())} (benzersiz test dizisi {h.test.nunique()})")
if len(H):
    print("\nÖrnekler:\n" + H.drop_duplicates(["tür", "test", "eğitim"]).head(15).to_string(index=False))
ok = len(H) == 0
C.record("B1 Fold içi örtüşme", ok,
         "3 şemada 0 lokus, 0 çift" if ok else
         f"lokus {int((H.tür == 'lokus').sum())}, 12-mer {int((H.tür == '12-mer').sum())} (benzersiz çift "
         f"{len(H.drop_duplicates(['tür', 'test', 'eğitim']))}); bkz. b1_fold_overlap_hits.csv")
