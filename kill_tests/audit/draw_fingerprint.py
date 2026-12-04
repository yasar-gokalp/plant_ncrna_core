"""Denetim: topluluk çekilişlerinin parmak izi. İki makinede aynı çıkmalı; farklıysa eşleştirme platforma bağlıdır."""
import os
os.chdir(os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
import os, sys, hashlib
sys.path[:0] = [".", "kill_tests"]
import numpy as np
import _common as C
cohort, pos = C.load_cohort(); pool = C.load_pool(cohort)
h = hashlib.md5()
for e in C.ENS_SEEDS:
    for d in C.ensemble_draws(pos, pool, e):
        h.update(",".join(d.id).encode())
print("ensemble çekiliş parmak izi:", h.hexdigest())
d0 = C.ensemble_draws(pos, pool, 0)[0]
print("E0 çekiliş0 ilk 10 id:", list(d0.id[:10]))
import run_matching_stability as ST
from sklearn.preprocessing import StandardScaler
sc = StandardScaler().fit(pool[ST.COVS].values)
Q = sc.transform(pool[ST.COVS].values); P = sc.transform(pos[ST.COVS].values)
dist = np.linalg.norm(Q - P[0], axis=1)
print("mesafe toplamı (16 basamak):", repr(float(dist.sum())), "| tekrar eden kovaryat satırı:", int(pool[ST.COVS].duplicated().sum()))
