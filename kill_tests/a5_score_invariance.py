"""
A5 — Skor tutarlılığı (protokol: Blok A).
Aynı dizinin skoru; FASTA'daki sırasından, ID'sinden ve aynı partideki diğer dizilerden bağımsız olmalı.
Kriter: maks. mutlak fark <= 1e-12 (makine hassasiyeti).
  Protokol değişikliği 1 (27 Kasım 2026, gerçek veride koşmadan önce): ilk kriter "birebir (fark = 0)" idi.
  Gerekçe: tek dizi ile parti halinde skorlama arasında kayan nokta toplama sırası ~1e-16 fark üretir;
  bu, skorun girdiden bağımsızlığıyla ilgili değildir. Ham farklar her durumda yazdırılır.

Bölüm 1 — Topluluk (yayımlanan model: E0, 10 çekiliş, tam veriyle eğitim; Dinük RF + 3-mer RF + 3-mer SVM):
  biber RefSeq sorgusundan 300 dizi; (a) orijinal FASTA, (b) ters sıra + yeni ID'ler, (c) tek tek skorlama,
  (d) aynı girdiyle ikinci çalıştırma.
Bölüm 2 — Uçtan uca CLI (score_fasta_kmer.py, Set A gerekli): orijinal FASTA ile karıştırılmış + yeniden
  adlandırılmış FASTA'nın skor CSV'leri diziye göre eşlenip karşılaştırılır.
"""
import os
import subprocess
import sys
import tempfile

import _common as C
import numpy as np
import pandas as pd

TOL = 1e-12
R, ST = C.R, C.ST
cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
draws = C.ensemble_draws(pos, pool, 0)
n = len(pos)
Fpos = R.features(pos)
Fneg = [R.features(d) for d in draws]
models = {m: [R.make_model(mt).fit(np.vstack([Fpos[feat], F[feat]]), np.r_[np.ones(n), np.zeros(n)]) for F in Fneg]
          for m, (feat, mt) in ST.MODELS.items()}


def ens_score(seqs):
    F = R.features(pd.DataFrame({"seq": list(seqs)}))
    return {m: np.mean([R.score(mod, F[ST.MODELS[m][0]]) for mod in models[m]], axis=0) for m in models}


tmp = tempfile.mkdtemp(prefix="kt_a5_")
q = C.load_queries(pool, species=("pepper",))["pepper"].head(300).reset_index(drop=True)


def write_fa(path, ids, seqs):
    with open(path, "w") as fh:
        fh.write("".join(f">{i}\n{s}\n" for i, s in zip(ids, seqs)))


def score_file(path):
    recs = R.read_fasta(path)
    sc = ens_score(recs.values())
    return {m: dict(zip(recs, v)) for m, v in sc.items()}


f1, f2 = os.path.join(tmp, "orig.fa"), os.path.join(tmp, "perm.fa")
write_fa(f1, q.id, q.seq)
perm = np.random.default_rng(7).permutation(len(q))[::-1]
new_ids = [f"r{j}" for j in range(len(q))]
back = {new_ids[j]: q.id[perm[j]] for j in range(len(q))}
write_fa(f2, new_ids, q.seq.values[perm])

s1, s2, s1b = score_file(f1), score_file(f2), score_file(f1)
ok, lines = True, []
for m in models:
    d_perm = max(abs(s1[m][back[r]] - v) for r, v in s2[m].items())
    d_rep = max(abs(s1[m][i] - s1b[m][i]) for i in s1[m])
    single = [ens_score([s])[m][0] for s in q.seq[:20]]
    d_single = max(abs(a - s1[m][i]) for a, i in zip(single, q.id[:20]))
    good = max(d_perm, d_rep, d_single) <= TOL
    ok &= good
    lines.append(f"{m}: sıra+ID {d_perm:.1e} | tekrar {d_rep:.1e} | tek tek {d_single:.1e}")
    print(f"{'OK  ' if good else 'HATA'} Topluluk {lines[-1]}")

# --- Bölüm 2: CLI ---
seta = os.path.join(R.SET_A_DIR, "plant_train.fa")
if os.path.exists(seta):
    outs = []
    for f in (f1, f2):
        r = subprocess.run([sys.executable, "score_fasta_kmer.py", "--fasta", f, "--label", "A5"],
                           capture_output=True, text=True, cwd=C.ROOT)
        if r.returncode != 0:
            print(r.stdout[-2000:], r.stderr[-2000:])
            raise SystemExit("score_fasta_kmer.py hata verdi")
        outs.append(pd.read_csv(f.rsplit(".", 1)[0] + "_kmer_scores.csv"))
    o1 = outs[0].set_index("id")
    o2 = outs[1].assign(id=outs[1].id.map(back)).set_index("id").reindex(o1.index)
    cols = [c for c in o1.columns if c not in ("length", "gc", "known_overlap", "lenGC_matched")]
    d = (o1[cols] - o2[cols]).abs().max().max()
    good = d <= TOL and len(o1) == len(outs[1])
    ok &= good
    lines.append(f"CLI score_fasta_kmer: maks fark {d:.1e} ({len(o1)} dizi)")
    print(f"{'OK  ' if good else 'HATA'} {lines[-1]}")
else:
    lines.append("CLI atlandı (Set A yok)")
    print("UYARI: Set A bulunamadı, CLI bölümü atlandı")

C.record("A5 Skor tutarlılığı", ok, " | ".join(lines))
