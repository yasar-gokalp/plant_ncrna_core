"""
run_matching_stability.py — Öldürme testi: Set B'nin iyi tür-dışı kalibrasyonu tek bir negatif
çekilişine mi bağlı?

Yöntem:
  1) Temiz Araport11 ncRNA/lncRNA negatif havuzu (rematch_set_B_clean.py ile aynı mantık):
     - Set B pozitif lokusları, Set A pozitifleriyle birebir/12-mer>=0.5 örtüşen lokuslar ve
       EVLncRNAs 3.0 dosyasındaki tüm ATxGxxxxx lokusları dışlanır; lokus başına 1 transkript.
  2) 84 Set B pozitifi sabit. Her tohum için İADESİZ eşleştirme: pozitifler rastgele sırada,
     her biri için standartlaştırılmış (uzunluk, GC, ekzon, izoform) uzaklıkta en yakın 5 adaydan
     biri rastgele seçilir ve havuzdan çıkarılır. Denge (Mann-Whitney p) raporlanır.
  3) Her çekiliş: Ath içi 5-kat gruplu CV (AUROC, FPR, Sens) + tam veriyle eğitip
     Ath/domates/biber/pirinç RefSeq lncRNA'larını skorla -> çağrı oranı, Konum, GC Q1→Q4.
  4) Referans: mevcut kohort ("orig") aynı şekilde değerlendirilir.

Öldürme kriteri (önceden): biber ve domates için Konum, çekilişlerin >=8/10'unda [-0.3, +0.3] içinde.
(Pirinçte Set B RF'nin başarısız olduğu biliniyor; raporlanır.)

Çalıştırma (plant_ncrna_core kökünden, venv ile):  python run_matching_stability.py [--draws 10]
"""
import argparse
import os
import re
import warnings

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

import rematch_set_B_clean as RM
import run_cross_benchmark_rf_svm as R
from utils import clean_id, load_fasta

if not os.environ.get("SHOW_WARNINGS"):
    warnings.filterwarnings("ignore")
EVL_CSV = "data/raw/evlncrnas3_plant/lncRNA_plant.csv"
# EVLncRNAs 3.0 Ath kayıtlarının dizileri (75 kaydın AGI/koordinatı yok -> regex yakalayamıyor).
EVL_FASTA = os.environ.get("EVL_FASTA", "data/raw/evlncrnas3_plant/evlncrnas3_ath.fa")
from utils import REFSEQ_DIR
QUERIES = {s: os.path.join(REFSEQ_DIR, f"refseq_{s}", "lnc_1000.fa") for s in ["ath", "tomato", "pepper", "rice"]}
MODELS = {"Dinük RF": ("Dinük(16)", "RF"), "3-mer RF": ("3-mer(64)", "RF"), "3-mer SVM": ("3-mer(64)", "SVM")}
COVS = ["length", "gc", "exon_count", "isoform_count"]


def called(mtype, s):
    return s >= (0.0 if mtype == "SVM" else 0.5)


def build_pool(cohort):
    tx = load_fasta(RM.FASTA_PATH)
    tx_bio, tx2g, g2tx, exc = RM.parse_gff3(RM.GFF_PATH)
    setA_pos = RM.load_set_a_positives()
    if os.path.exists(EVL_FASTA):
        evl_seqs = [v.upper().replace("U", "T") for v in load_fasta(EVL_FASTA).values()]
        print(f"EVLncRNAs3 dizileri dışlamaya eklendi: {len(evl_seqs)}", flush=True)
        setA_pos = setA_pos + evl_seqs
    else:
        print(f"UYARI: {EVL_FASTA} yok -> AGI'si olmayan EVLncRNAs3 kayıtları yalnız Set A örtüşmesiyle dışlanıyor",
              flush=True)
    exact = set(setA_pos)
    ks, inv = RM.build_kmer_index(setA_pos)
    evl_loci = set(re.findall(r"AT[1-5CM]G\d{5}", open(EVL_CSV, errors="ignore").read().upper()))
    posB = set(cohort.loc[cohort.label == 1, "locus"])
    nc = [t for t, b in tx_bio.items() if ("ncRNA" in b or "lnc" in b) and t in tx]
    overlap = set()
    for t in nc:
        s = tx[t].upper().replace("U", "T")
        if s in exact or RM.has_kmer_overlap(s, ks, inv):
            overlap.add(tx2g.get(t, t.split(".")[0]))
    excl = posB | overlap | evl_loci
    rows, seen = [], set()
    for t in sorted(nc):
        g = tx2g.get(t, t.split(".")[0])
        if g in excl or g in seen:
            continue
        seen.add(g)
        s = tx[t].upper().replace("U", "T")
        rows.append({"id": t, "seq": s, "length": len(s), "gc": (s.count("G") + s.count("C")) / max(len(s), 1),
                     "exon_count": exc.get(t, 1), "isoform_count": len(g2tx.get(g, [t])), "locus": g, "label": 0})
    print(f"Havuz: {len(rows)} lokus | dışlanan: SetB poz {len(posB)}, SetA örtüşme {len(overlap)}, "
          f"EVLncRNAs3 AT lokus {len(evl_loci)}", flush=True)
    pool = pd.DataFrame(rows)
    pool.attrs["known_pos"] = setA_pos
    return pool


def draw(pos, pool, seed, k=5):
    rng = np.random.default_rng(seed)
    sc = StandardScaler().fit(pool[COVS].values)
    P, Q = sc.transform(pos[COVS].values), sc.transform(pool[COVS].values)
    avail = np.ones(len(pool), bool)
    pick = np.empty(len(pos), int)
    for i in rng.permutation(len(pos)):
        d = np.linalg.norm(Q - P[i], axis=1)
        d[~avail] = np.inf
        cand = np.argsort(d, kind="stable")[:k]
        j = rng.choice(cand)
        pick[i] = j
        avail[j] = False
    neg = pool.iloc[pick].reset_index(drop=True)
    bal = {c: mannwhitneyu(pos[c], neg[c])[1] for c in COVS}
    return neg, bal


def draw_stratified(pos, pool, seed, k=5):
    """v2 eşleştirmesi: aday yalnız aynı bağlam×biyotip katmanından ('stratum' sütunu, bkz.
    annotation_context.add_strata); katman içinde standartlaştırılmış 4 kovaryatta en yakın k adaydan
    biri rastgele, iadesiz. Ölçekleyici v1'deki gibi tüm havuza oturtulur."""
    rng = np.random.default_rng(seed)
    sc = StandardScaler().fit(pool[COVS].values)
    P, Q = sc.transform(pos[COVS].values), sc.transform(pool[COVS].values)
    ps, qs = pos["stratum"].values, pool["stratum"].values
    avail = np.ones(len(pool), bool)
    pick = np.empty(len(pos), int)
    for i in rng.permutation(len(pos)):
        ok = avail & (qs == ps[i])
        if not ok.any():
            raise ValueError(f"Katman '{ps[i]}' için havuzda uygun aday kalmadı (pozitif {pos.id.iloc[i]})")
        d = np.linalg.norm(Q - P[i], axis=1)
        d[~ok] = np.inf
        cand = np.argsort(d, kind="stable")[:min(k, int(ok.sum()))]
        j = rng.choice(cand)
        pick[i] = j
        avail[j] = False
    neg = pool.iloc[pick].reset_index(drop=True)
    bal = {c: mannwhitneyu(pos[c], neg[c])[1] for c in COVS}
    bal["katman_eşleşme"] = float((neg["stratum"].values == ps).mean())
    return neg, bal


def evaluate(train_df, groups, queries):
    y = train_df.label.values
    F = R.features(train_df)
    res = {}
    keeps = {sp: ~R.leaked_mask(qdf.seq, train_df.seq) for sp, (qdf, _, _) in queries.items()}
    for m, (feat, mt) in MODELS.items():
        X = F[feat]
        oof = np.zeros(len(y))
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=42).split(X, y, groups):
            oof[te] = R.score(R.make_model(mt).fit(X[tr], y[tr]), X[te])
        fpr, sens = called(mt, oof[y == 0]).mean(), called(mt, oof[y == 1]).mean()
        res[(m, "AUROC")] = roc_auc_score(y, oof)
        model = R.make_model(mt).fit(X, y)
        for sp, (qdf, qF, gcq) in queries.items():
            keep = keeps[sp]
            c = called(mt, R.score(model, qF[feat]))[keep]
            rate = c.mean()
            res[(m, f"{sp} konum")] = (rate - fpr) / (sens - fpr) if sens - fpr > 0.05 else np.nan
            g = gcq[keep]
            res[(m, f"{sp} GC Q1-Q4")] = c[g == 0].mean() - c[g == g.max()].mean()
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=10)
    a = ap.parse_args()

    cohort = pd.read_csv(RM.COHORT_CSV)
    cseq = {k: v.upper().replace("U", "T") for k, v in load_fasta(RM.COHORT_FA).items()}
    cohort["seq"] = cohort.id.map(cseq)
    pos = cohort[cohort.label == 1].reset_index(drop=True)
    pool = build_pool(cohort)

    queries = {}
    for sp, f in QUERIES.items():
        q = pd.DataFrame(list(R.read_fasta(f).items()), columns=["id", "seq"])
        q = q[q.seq.str.len() >= 200].reset_index(drop=True)
        known = R.leaked_mask(q.seq, pd.Series(pool.attrs["known_pos"]))
        q = q[~known].reset_index(drop=True)   # bilinen fonksiyonel lncRNA'lar sorgudan çıkarılır
        gc = q.seq.map(lambda s: (s.count("G") + s.count("C")) / len(s))
        queries[sp] = (q, R.features(q), pd.qcut(gc, 4, labels=False).values)
        print(f"Sorgu {sp}: {len(q)} dizi (bilinen fonksiyonel çıkarıldı: {known.sum()})", flush=True)

    rows = []
    orig = cohort.copy()
    orig["group"] = R.merged_groups(orig, n_pairs=len(orig) // 2)
    r = evaluate(orig, orig.group.values, queries)
    r["çekiliş"] = "orig"
    rows.append(r)
    print("orig tamam", flush=True)

    def one_draw(sd):
        neg, bal = draw(pos, pool, seed=1000 + sd)
        df = pd.concat([pos.assign(group=range(len(pos))), neg.assign(group=range(len(neg)))], ignore_index=True)
        r = evaluate(df, df.group.values, queries)
        r["çekiliş"] = f"s{sd}"
        r.update({("denge", c): p for c, p in bal.items()})
        return r, bal

    # Her çekiliş kendi tohumuyla (1000+sd) bağımsız: paralel ve sıralı koşu birebir aynı sonucu verir.
    from joblib import Parallel, delayed
    from utils import n_jobs
    for sd, (r, bal) in enumerate(Parallel(n_jobs=min(n_jobs(), a.draws))(delayed(one_draw)(sd)
                                                                          for sd in range(a.draws))):
        rows.append(r)
        print(f"çekiliş {sd}: denge p " + " ".join(f"{c}={p:.2f}" for c, p in bal.items()), flush=True)

    res = pd.DataFrame(rows).set_index("çekiliş")
    res.columns = pd.MultiIndex.from_tuples(res.columns)
    res.to_csv("matching_stability_results.csv")
    draws = res.drop(index="orig")

    print(f"\n=== ÖZET: {len(draws)} çekiliş (ort ± SS [min, max]) | orig ===")
    pd.set_option("display.width", 250)
    summ = []
    for m in MODELS:
        for metric in ["AUROC"] + [f"{s} konum" for s in QUERIES] + [f"{s} GC Q1-Q4" for s in QUERIES]:
            v = draws[(m, metric)].astype(float)
            summ.append({"Model": m, "Metrik": metric,
                         "çekilişler": f"{v.mean():+.2f} ± {v.std():.2f} [{v.min():+.2f}, {v.max():+.2f}]",
                         "orig": f"{float(res.loc['orig', (m, metric)]):+.2f}",
                         "[-0.3,0.3] içinde": f"{((v >= -0.3) & (v <= 0.3)).sum()}/{len(v)}" if "konum" in metric else ""})
    print(pd.DataFrame(summ).to_string(index=False))
    print("\nKaydedildi: matching_stability_results.csv")


if __name__ == "__main__":
    main()
