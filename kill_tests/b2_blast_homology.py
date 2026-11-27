"""
B2 — Paralog/homoloji (protokol: Blok B, ÖLÜMCÜL).
12-mer eşiğinin altında kalan homolojiyi BLASTN ile yakalar ve topluluğun Ath içi CV'sini homolojiye
kapalı biçimde yeniden değerlendirir.

1) Evren: 84 pozitif + 3 topluluğun (3×10 çekiliş) tüm negatifleri (id'ye göre tekil).
2) Hepsi-hepsine BLASTN (iki iplik, -evalue 1e-5). Bir çift homolog sayılır: e <= 1e-5 VE HSP'lerin
   birleşimi kısa dizinin >= %50'sini kapsıyor. Homologlar Union-Find ile kümelenir.
3) Topluluk CV'si (run_matching_ensemble ile aynı tohumlar/çekilişler), iki değişiklikle:
   a) fold ataması: yayımlanan run_matching_ensemble.ensemble_folds (B1 düzeltmesi dahil) başlangıç
      alınır; bir BLAST kümesinin tüm pozitifleri kümenin en küçük indeksli pozitifinin fold'una taşınır,
   b) her çekiliş modelinin eğitim setinden, test setindeki herhangi bir diziyle homolog olan TÜM diziler
      (pozitif ya da negatif) çıkarılır. Test seti değişmez.
   Doğrulama: homoloji listesi boşken aynı kod, yayımlanan topluluk AUROC'unu (Dinük RF, E0) birebir
   vermelidir; vermezse betik durur.
4) AUROC [%95 GA]: küme bazlı bootstrap (2000 tekrar, kümeler iadeli örneklenir).
Kriter (protokol): Dinük RF (4. maddenin modeli) için AUROC düşüşü <= 0.05 (karşılaştırma:
results/matching_ensemble_results.csv) VE alt %95 sınır > 0.60. Diğer modeller bilgi için raporlanır.
Gereksinim: blastn + makeblastdb (Ubuntu: sudo apt install ncbi-blast+).
"""
import os
import shutil
import subprocess
import tempfile

import _common as C
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import run_matching_ensemble as ME

R, ST = C.R, C.ST
EVALUE, COV_T, N_BOOT = 1e-5, 0.5, 2000

for tool in ("blastn", "makeblastdb"):
    if not shutil.which(tool):
        raise SystemExit(f"{tool} bulunamadı. Kurulum: sudo apt install ncbi-blast+")

cohort, pos = C.load_cohort()
pool = C.load_pool(cohort)
ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
U = {}
for t, s in zip(pos.id, pos.seq):
    U[t] = s
for ds in ens.values():
    for d in ds:
        for t, s in zip(d.id, d.seq):
            U.setdefault(t, s)
ids = list(U)
print(f"Evren: {len(ids)} dizi ({len(pos)} poz)", flush=True)

# ---------- BLASTN hepsi-hepsine ----------
tmp = tempfile.mkdtemp(prefix="kt_b2_")
fa = os.path.join(tmp, "u.fa")
with open(fa, "w") as fh:
    fh.write("".join(f">s{i}\n{U[t]}\n" for i, t in enumerate(ids)))
subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", os.path.join(tmp, "db")],
               check=True, capture_output=True)
out = os.path.join(tmp, "hits.tsv")
subprocess.run(["blastn", "-query", fa, "-db", os.path.join(tmp, "db"), "-evalue", str(EVALUE),
                "-strand", "both", "-max_target_seqs", "5000", "-max_hsps", "50", "-num_threads", "4",
                "-outfmt", "6 qseqid sseqid evalue qstart qend sstart send qlen slen", "-out", out], check=True)
H = pd.read_csv(out, sep="\t", header=None,
                names=["q", "s", "evalue", "qstart", "qend", "sstart", "send", "qlen", "slen"])
H = H[H.q != H.s]


def covered(iv):
    iv = sorted((min(a, b), max(a, b)) for a, b in iv)
    tot, cs, ce = 0, None, None
    for a, b in iv:
        if cs is None or a > ce + 1:
            if cs is not None:
                tot += ce - cs + 1
            cs, ce = a, b
        else:
            ce = max(ce, b)
    return tot + (ce - cs + 1 if cs is not None else 0)


pairs = set()
for (q, s), g in H.groupby(["q", "s"]):
    qlen, slen = g.qlen.iloc[0], g.slen.iloc[0]
    cov = (covered(zip(g.qstart, g.qend)) / qlen if qlen <= slen
           else covered(zip(g.sstart, g.send)) / slen)
    if cov >= COV_T:
        i, j = int(q[1:]), int(s[1:])
        pairs.add((min(i, j), max(i, j)))
print(f"BLASTN homolog çift (e<={EVALUE}, kapsama>={COV_T:.0%}): {len(pairs)}", flush=True)

parent = list(range(len(ids)))


def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


for i, j in pairs:
    parent[find(j)] = find(i)
clu = np.array([find(i) for i in range(len(ids))])
IDX = {t: i for i, t in enumerate(ids)}
nbr = {i: set() for i in range(len(ids))}
for i, j in pairs:
    nbr[i].add(j)
    nbr[j].add(i)
pc = clu[[IDX[t] for t in pos.id]]
multi = pd.Series(pc).value_counts()
print(f"Birden çok pozitif içeren küme: {(multi > 1).sum()} (toplam {int(multi[multi > 1].sum())} pozitif)")
tp = sum(1 for i, j in pairs if i < len(pos) and j < len(pos))
print(f"poz-poz homolog çift: {tp} | poz-neg / neg-neg: {len(pairs) - tp}")

# ---------- fold ataması ----------
n = len(pos)
fold = np.empty(n, int)
for f, (_, te) in enumerate(ME.ensemble_folds(pos)):
    fold[te] = f
base_fold = fold.copy()
moved, first = 0, {}
for i in range(n):
    if pc[i] in first:
        fold[i] = fold[first[pc[i]]]
    else:
        first[pc[i]] = i
moved = int((fold != base_fold).sum())
print(f"Fold değiştiren pozitif (B1 fold'larına göre): {moved}")


def to_folds(fl):
    return [(np.where(fl != f)[0], np.where(fl == f)[0]) for f in range(5)]


folds = to_folds(fold)


def boot_ci(y, s, groups, rng):
    gs = np.unique(groups)
    members = {g: np.where(groups == g)[0] for g in gs}
    vals = []
    for _ in range(N_BOOT):
        idx = np.concatenate([members[g] for g in rng.choice(gs, len(gs))])
        if len(set(y[idx])) == 2:
            vals.append(roc_auc_score(y[idx], s[idx]))
    return np.percentile(vals, [2.5, 97.5])


def cv(draws, feat, mt, folds, nbr, stats=None):
    Fneg = [R.features(d) for d in draws]
    ys, ss, gg = [], [], []
    for tr_i, te_i in folds:
        te_neg = sorted({d.id.iloc[i] for d in draws for i in te_i})
        te_ids = list(pos.id.iloc[te_i]) + te_neg
        te_idx = {IDX[t] for t in te_ids}
        homo = set().union(*(nbr[i] for i in te_idx)) if te_idx else set()   # testle homolog olanlar
        te_feat = {}
        for d, F in zip(draws, Fneg):
            for i in te_i:
                te_feat.setdefault(d.id.iloc[i], F[feat][i])
        Xte = np.vstack([Fpos[feat][te_i], np.array([te_feat[t] for t in te_neg])])
        yte = np.r_[np.ones(len(te_i)), np.zeros(len(te_neg))]
        sc = []
        for d, F in zip(draws, Fneg):
            kp = [i for i in tr_i if IDX[pos.id.iloc[i]] not in homo]
            # test negatifleri eğitimde kullanılmaz (yayımlanan kural) + homologlar çıkarılır
            kn = [i for i in tr_i if IDX[d.id.iloc[i]] not in te_idx and IDX[d.id.iloc[i]] not in homo]
            if stats is not None:
                stats["poz"] += len(tr_i) - len(kp)
                stats["neg"] += sum(1 for i in tr_i if IDX[d.id.iloc[i]] not in te_idx
                                    and IDX[d.id.iloc[i]] in homo)
            Xtr = np.vstack([Fpos[feat][kp], F[feat][kn]])
            ytr = np.r_[np.ones(len(kp)), np.zeros(len(kn))]
            sc.append(R.score(R.make_model(mt).fit(Xtr, ytr), Xte))
        ys.append(yte)
        ss.append(np.mean(sc, axis=0))
        gg.append(np.array([clu[IDX[t]] for t in te_ids]))
    return np.concatenate(ys), np.concatenate(ss), np.concatenate(gg)


base = pd.read_csv(os.path.join(C.ROOT, "results", "matching_ensemble_results.csv"), header=[0, 1], index_col=0)
Fpos = R.features(pos)

# --- doğrulama: homoloji yokken yayımlanan sonucu birebir veriyor mu? ---
empty = {i: set() for i in range(len(ids))}
y0, s0, _ = cv(ens[0], "Dinük(16)", "RF", to_folds(base_fold), empty)
a0, b0 = roc_auc_score(y0, s0), float(base.loc["E0", ("Dinük RF", "AUROC")])
print(f"Doğrulama (homoloji yok, Dinük RF E0): {a0:.12f} vs yayımlanan {b0:.12f}", flush=True)
if abs(a0 - b0) > 1e-9:
    raise SystemExit("Yeniden uygulanan CV yayımlanan sonucu vermiyor -> B2 sonucu geçersiz, durduruldu")

rows, stats = [], {"poz": 0, "neg": 0}
rng = np.random.default_rng(42)
for m, (feat, mt) in ST.MODELS.items():
    aucs, cis = [], []
    for e, draws in ens.items():
        y, s, g = cv(draws, feat, mt, folds, nbr, stats if m == "Dinük RF" else None)
        aucs.append(roc_auc_score(y, s))
        cis.append(boot_ci(y, s, g, rng))
    b = base[(m, "AUROC")].astype(float).values
    lo = min(c[0] for c in cis)
    rows.append({"Model": m, "AUROC önce (3 top.)": " ".join(f"{x:.3f}" for x in b),
                 "AUROC B2 (3 top.)": " ".join(f"{x:.3f}" for x in aucs),
                 "düşüş (ort)": round(b.mean() - np.mean(aucs), 3),
                 "%95 GA (en kötü topluluk)": f"[{lo:.3f}, {max(c[1] for c in cis):.3f}]",
                 "alt sınır": round(lo, 3)})
    print(f"{m}: önce {b.mean():.3f} -> B2 {np.mean(aucs):.3f} | en düşük alt GA {lo:.3f}", flush=True)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(C.RES, "b2_blast_homology.csv"), index=False)
pd.set_option("display.width", 250)
print("\n" + res.to_string(index=False))
print(f"\nYalnız homoloji nedeniyle eğitimden çıkarılan (Dinük RF, 3 topluluk × 5 fold × 10 çekiliş toplamı): "
      f"{stats['poz']} pozitif, {stats['neg']} negatif örnek")
d = res[res.Model == "Dinük RF"].iloc[0]
ok = d["düşüş (ort)"] <= 0.05 and d["alt sınır"] > 0.60
C.record("B2 Paralog/homoloji", ok,
         f"{len(pairs)} BLAST homolog çift, {moved} pozitif fold değiştirdi; Dinük RF AUROC düşüşü "
         f"{d['düşüş (ort)']:+.3f}, alt GA {d['alt sınır']:.3f}")
