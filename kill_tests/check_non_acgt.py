"""
A4 düzeltmesinin etki kontrolü: kfreq artık geçerli (ACGT) k-mer sayısına bölüyor. ACGT dışı karakter
içermeyen dizilerde sonuç önceki sürümle matematiksel olarak birebir aynıdır. Bu betik, yayımlanan
analizlerde kullanılan tüm dizilerde ACGT dışı karakter sayar. Hepsi 0 ise önceki sonuçlar değişmez.
"""
import os
import re

import _common as C
import pandas as pd

R, ST = C.R, C.ST
bad = re.compile(r"[^ACGT]")
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
sets = {"kohort (84 çift)": cohort.seq, "negatif havuzu": pool.seq}
for sp, f in ST.QUERIES.items():
    sets[f"RefSeq sorgu {sp}"] = pd.Series(list(R.read_fasta(f).values()))
if os.path.exists(os.path.join(R.SET_A_DIR, "plant_train.fa")):
    sets["Set A"] = R.load_set_A().seq
tot = 0
for name, s in sets.items():
    n = int(s.map(lambda x: bool(bad.search(x))).sum())
    tot += n
    print(f"{name:22s}: {len(s):5d} dizi, ACGT dışı içeren {n}")
print("\nSONUÇ:", "hiçbir dizide yok -> kfreq değişikliği önceki sonuçları etkilemez" if tot == 0
      else f"{tot} dizi etkilenir -> etkilenen analizler yeniden koşturulmalı")
