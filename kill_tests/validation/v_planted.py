"""
v_planted.py — Tool 1'in kendisinin doğrulanması: bilerek eklenen kusurlar (planted-flaw) simülasyonu.

Soru: Tool 1'in ön kayıtlı kriterleri (C1 kovaryat kısayolu, V2-3 sinyal, C4 permütasyon null,
B1 katman sızıntısı) doğru cevabı BİLDİĞİMİZ veri setlerinde doğru karar veriyor mu?

Veri: Araport11 ncRNA havuzu (cache/kt_pool.pkl, kill_tests/_common.load_pool ile aynı) ve
Araport11 çok-izoformlu ncRNA genleri. Gerçek EVLncRNAs pozitifleri BU simülasyonlarda kullanılmaz;
etiketler yapaydır, bu yüzden her senaryonun doğru cevabı bilinir.

Senaryolar (her biri R tekrar):
  S0  Null: pozitif = havuzdan rastgele 84 lokus, negatif = Tool 1 eşleştirmesi (ST.draw).
      Doğru cevap: sinyal YOK, kısayol YOK.
  S1  Kovaryat kısayolu: pozitif = uzun ve GC'si yüksek lokuslardan 84 (dizi bileşiminde bilinçli
      sinyal yok, yalnız kovaryat farkı). İki kol: (a) naif rastgele negatif, (b) Tool 1 eşleştirmesi.
      Doğru cevap: (a) C1 kısayolu YAKALAMALI; (b) eşleştirme kısayolu gidermeli.
  S2  İzoform sızıntısı: her sınıf 28 gen x 3 izoform, etiket genlere rastgele (sinyal yok).
      İki kol: naif StratifiedKFold vs Tool 1 grup CV'si (merged_groups).
      Doğru cevap: naif CV şişer; B1 sızıntıyı sayar; Tool 1 CV'si ~0.5 verir.
  S3  Gerçek sinyal (güç): pozitifler, kovaryatlardan bağımsız bir bileşim özelliğine (CpG o/e,
      GC'ye göre artık) göre beta gücüyle eğilimli seçilir; negatif = Tool 1 eşleştirmesi.
      Doğru cevap: beta > 0'da sinyal VAR, kısayol YOK. Güç eğrisi = V2-3'ün geçme oranı.

Kriterler kill_tests/c1_covariates.py, v2_criteria.py ve c4_permutation_null.py'deki ön kayıtlı
eşiklerle AYNIDIR; bu betik hiçbir eşiği ayarlamaz.

Çalıştırma:  python kill_tests/validation/v_planted.py [--reps 30] [--perm-reps 10] [--jobs 2]
Çıktı:      results/validation/planted_raw.csv, planted_summary.csv, planted_summary.md
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import _common as C  # noqa: E402  (repo kökünü sys.path'e ekler, cwd'yi köke alır)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold  # noqa: E402

import rematch_set_B_clean as RM  # noqa: E402
import run_cross_benchmark_rf_svm as R  # noqa: E402
import run_matching_stability as ST  # noqa: E402
from utils import load_fasta, merged_groups  # noqa: E402

COVS = ST.COVS
N_POS = 84
OUT = os.path.join(C.ROOT, "results", "validation")
os.makedirs(OUT, exist_ok=True)


# ---------------------------------------------------------------- yardımcılar
def fast_auc(y, s):
    y = np.asarray(y)
    r = pd.Series(s).rank().values
    n1 = y.sum()
    n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


BOOT = os.environ.get("VP_BOOT", "id")  # id: her transkript bağımsız (mevcut V2-3) | group: merged_groups


def boot_ci(y, s, rng, groups=None, n=1000):
    y, s = np.asarray(y), np.asarray(s)
    vals = np.empty(n)
    if BOOT == "group" and groups is not None:
        ug = np.unique(groups)
        members = [np.where(groups == g)[0] for g in ug]
        for b in range(n):
            idx = np.concatenate([members[i] for i in rng.integers(0, len(ug), len(ug))])
            yy = y[idx]
            vals[b] = fast_auc(yy, s[idx]) if 0 < yy.sum() < len(yy) else np.nan
        return np.nanpercentile(vals, [2.5, 97.5])
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    for b in range(n):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals[b] = fast_auc(y[idx], s[idx])
    return np.percentile(vals, [2.5, 97.5])


def rf():
    # Tool 1 ile aynı model (run_cross_benchmark_rf_svm.make_model("RF"))
    return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42, n_jobs=1)


def oof_scores(X, y, groups, seed, grouped=True):
    oof = np.zeros(len(y))
    if grouped:
        split = StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(X, y, groups)
    else:
        split = StratifiedKFold(5, shuffle=True, random_state=seed).split(X, y)
    for tr, te in split:
        oof[te] = rf().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return oof


def dinuc(seqs):
    return np.array([R.kfreq(s, R.K2, 2) for s in seqs])


def cohort_df(pos, neg):
    """Tool 1 düzeni: önce 84 pozitif, sonra aynı sırada eşleşmiş 84 negatif."""
    df = pd.concat([pos.assign(label=1), neg.assign(label=0)], ignore_index=True)
    return df[["id", "seq", "locus"] + COVS + ["label"]]


def b1_cross_fold_pairs(df, folds):
    """B1: farklı katmanlara düşen aynı-lokus ya da homolog (12-mer containment >= 0.5) çift sayısı."""
    from utils import homology_groups
    hg = homology_groups(df.seq.tolist())
    n = 0
    for key in (df.locus.values, hg):
        for v in pd.unique(key):
            idx = np.where(key == v)[0]
            if len(idx) > 1 and len(set(folds[idx])) > 1:
                n += 1
    return n


def audit(df, seed, grouped=True, n_perm=0):
    """Tool 1'in ön kayıtlı kriterlerini bir kohort üzerinde uygular."""
    rng = np.random.default_rng(seed)
    y = df.label.values
    groups = merged_groups(df.assign(seq=df.seq), n_pairs=len(df) // 2)
    Xd = dinuc(df.seq)
    Xc = df[COVS].values.astype(float)

    s = oof_scores(Xd, y, groups, seed, grouped)
    auc = fast_auc(y, s)
    lo, hi = boot_ci(y, s, rng, groups)

    sc = oof_scores(Xc, y, groups, seed, grouped)
    cauc = fast_auc(y, sc)
    clo, chi = boot_ci(y, sc, rng, groups)
    uni = max(max(fast_auc(y, df[c].values), 1 - fast_auc(y, df[c].values)) for c in COVS)

    # B1 için katman ataması
    folds = np.empty(len(y), int)
    split = (StratifiedGroupKFold(5, shuffle=True, random_state=seed).split(Xd, y, groups) if grouped
             else StratifiedKFold(5, shuffle=True, random_state=seed).split(Xd, y))
    for f, (_, te) in enumerate(split):
        folds[te] = f

    out = {"dinuc_auc": auc, "dinuc_lo": lo, "dinuc_hi": hi,
           "V2_3_signal": lo > 0.5,                       # ön kayıt: alt %95 sınırı > 0.5
           "cov_auc": cauc, "cov_lo": clo, "cov_hi": chi,
           "C1_shortcut_flag": not (clo <= 0.5 <= chi),   # ön kayıt: GA 0.5'i içermiyorsa kısayol
           "uni_max": uni, "C1_uni_flag": uni >= 0.65,
           "B1_cross_pairs": b1_cross_fold_pairs(df, folds)}

    if n_perm:
        null = []
        for p in range(n_perm):
            flip = np.random.default_rng(10_000 + p).random(len(y) // 2) < 0.5  # c4 ile aynı çift-içi takas
            yp = y.copy()
            half = len(y) // 2
            yp[:half][flip], yp[half:][flip] = 0, 1
            null.append(fast_auc(yp, oof_scores(Xd, yp, groups, seed, grouped)))
        null = np.array(null)
        out["C4_pass"] = bool(auc > np.quantile(null, 0.99) and abs(null.mean() - 0.5) <= 0.03)
        out["C4_null_mean"] = null.mean()
    return out


# ---------------------------------------------------------------- senaryolar
def matched_neg(pos, pool, seed):
    rest = pool[~pool.locus.isin(pos.locus)].reset_index(drop=True)
    neg, _ = ST.draw(pos, rest, seed)
    return neg


def s0(pool, seed, n_perm):
    rng = np.random.default_rng(seed)
    pos = pool.iloc[rng.choice(len(pool), N_POS, replace=False)].reset_index(drop=True)
    return audit(cohort_df(pos, matched_neg(pos, pool, seed)), seed, n_perm=n_perm)


def s1(pool, seed, arm):
    rng = np.random.default_rng(seed)
    cand = pool[(pool.length > pool.length.quantile(0.6)) & (pool.gc > pool.gc.quantile(0.5))]
    pos = cand.iloc[rng.choice(len(cand), N_POS, replace=False)].reset_index(drop=True)
    rest = pool[~pool.locus.isin(pos.locus)].reset_index(drop=True)
    if arm == "naive":
        neg = rest.iloc[rng.choice(len(rest), N_POS, replace=False)].reset_index(drop=True)
    else:
        neg = matched_neg(pos, pool, seed)
    return audit(cohort_df(pos, neg), seed)


def s2(iso, seed, grouped):
    rng = np.random.default_rng(seed)
    genes = rng.choice(iso.locus.unique(), 56, replace=False)
    sub = pd.concat([iso[iso.locus == gname].sample(3, random_state=seed) for gname in genes])
    lab = dict(zip(genes, [1] * 28 + [0] * 28))
    sub = sub.assign(label=sub.locus.map(lab))
    pos = sub[sub.label == 1].drop(columns="label").reset_index(drop=True)
    neg = sub[sub.label == 0].drop(columns="label").reset_index(drop=True)
    return audit(cohort_df(pos, neg), seed, grouped=grouped)


def cpg_resid(pool):
    """CpG o/e'nin GC ve uzunluğa göre artığı: kovaryatlardan bağımsız, bilinçli bileşim sinyali."""
    s = pool.seq
    cg = s.str.count("CG") / (pool.length - 1)
    c = s.str.count("C") / pool.length
    g = s.str.count("G") / pool.length
    oe = cg / (c * g + 1e-9)
    A = np.c_[np.ones(len(pool)), pool.gc, np.log(pool.length)]
    beta, *_ = np.linalg.lstsq(A, oe, rcond=None)
    r = oe - A @ beta
    return (r - r.mean()) / r.std()


def s3(pool, z, seed, b, n_perm):
    rng = np.random.default_rng(seed)
    w = np.exp(b * np.clip(z, -3, 3))
    pos = pool.iloc[rng.choice(len(pool), N_POS, replace=False, p=w / w.sum())].reset_index(drop=True)
    return audit(cohort_df(pos, matched_neg(pos, pool, seed)), seed, n_perm=n_perm)


def load_isoforms():
    tx = load_fasta(RM.FASTA_PATH)
    tx_bio, tx2g, g2tx, exc = RM.parse_gff3(RM.GFF_PATH)
    rows = []
    for t, b in tx_bio.items():
        if ("ncRNA" in b or "lnc" in b) and t in tx:
            g = tx2g.get(t, t.split(".")[0])
            if len(g2tx.get(g, [])) >= 3:
                s = tx[t].upper().replace("U", "T")
                if len(s) >= 200:
                    rows.append({"id": t, "seq": s, "locus": g, "length": len(s),
                                 "gc": (s.count("G") + s.count("C")) / len(s), "exon_count": exc.get(t, 1),
                                 "isoform_count": len(g2tx[g])})
    iso = pd.DataFrame(rows)
    keep = iso.locus.value_counts()
    return iso[iso.locus.isin(keep[keep >= 3].index)].reset_index(drop=True)


# ---------------------------------------------------------------- ana akış
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--perm-reps", type=int, default=10, help="C4 permütasyon testi koşulan tekrar sayısı")
    ap.add_argument("--n-perm", type=int, default=50)
    ap.add_argument("--jobs", type=int, default=None, help="paralel iş (varsayılan: PNC_N_JOBS / SLURM_CPUS_PER_TASK / 2)")
    ap.add_argument("--rep-start", type=int, default=None,
                    help="SLURM dizi işleri için: yalnız [rep-start, rep-start+reps) tekrarlarını koş "
                         "(varsayılan 0 ya da SLURM_ARRAY_TASK_ID*reps). Tohumlar mutlak tekrar numarasına bağlıdır.")
    ap.add_argument("--merge", default="", help="parça ham dosyalarını (glob) birleştirip yalnız özet üret")
    ap.add_argument("--only", default="", help="virgülle senaryo öneki, ör. 'S0,S2,S3' (boş = hepsi)")
    ap.add_argument("--tag", default="", help="çıktı dosya adı eki, ör. '_groupboot'")
    a = ap.parse_args()
    t0 = time.time()
    if a.merge:
        import glob
        files = sorted(glob.glob(a.merge))
        if not files:
            sys.exit(f"--merge: '{a.merge}' ile eşleşen dosya yok")
        raw = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        print(f"{len(files)} parça birleştirildi ({len(raw)} satır)")
        return summarize(raw, a.tag, t0)
    from utils import n_jobs
    jobs_n = a.jobs or n_jobs(2)
    if a.rep_start is None:
        tid = os.environ.get("SLURM_ARRAY_TASK_ID")
        a.rep_start = int(tid) * a.reps if tid and tid.isdigit() else 0
    rep_range = range(a.rep_start, a.rep_start + a.reps)

    cohort, _ = C.load_cohort()
    pool = C.load_pool(cohort)
    pool = pool[pool.length >= 200].reset_index(drop=True)
    z = cpg_resid(pool).values
    iso = load_isoforms()
    print(f"havuz {len(pool)} lokus | izoform havuzu {iso.locus.nunique()} gen", flush=True)

    jobs = []
    for r in rep_range:
        sd = 20_000 + r
        npm = a.n_perm if r < a.perm_reps else 0
        jobs += [("S0 null", "Tool 1 eşleştirme", lambda sd=sd, npm=npm: s0(pool, sd, npm)),
                 ("S1 kovaryat kısayolu", "naif negatif", lambda sd=sd: s1(pool, sd, "naive")),
                 ("S1 kovaryat kısayolu", "Tool 1 eşleştirme", lambda sd=sd: s1(pool, sd, "matched")),
                 ("S2 izoform sızıntısı", "naif KFold", lambda sd=sd: s2(iso, sd, False)),
                 ("S2 izoform sızıntısı", "Tool 1 grup CV", lambda sd=sd: s2(iso, sd, True))]
        for b in (0.5, 1.0, 1.5):
            jobs.append((f"S3 gerçek sinyal b={b}", "Tool 1 eşleştirme",
                         lambda sd=sd, b=b, npm=npm: s3(pool, z, sd, b, npm)))

    if a.only:
        keep = tuple(x.strip() for x in a.only.split(","))
        jobs = [j for j in jobs if j[0].startswith(keep)]

    def run(sc, arm, f, r):
        o = f()
        o.update(scenario=sc, arm=arm)
        return o

    res = Parallel(n_jobs=jobs_n, verbose=5)(delayed(run)(sc, arm, f, i) for i, (sc, arm, f) in enumerate(jobs))
    raw = pd.DataFrame(res)
    raw.to_csv(os.path.join(OUT, f"planted_raw{a.tag}.csv"), index=False)
    summarize(raw, a.tag, t0)


def summarize(raw, tag, t0):
    g = raw.groupby(["scenario", "arm"], sort=False)
    summ = g.agg(n=("dinuc_auc", "size"),
                 dinuc_auc_median=("dinuc_auc", "median"),
                 signal_rate=("V2_3_signal", "mean"),
                 cov_auc_median=("cov_auc", "median"),
                 shortcut_flag_rate=("C1_shortcut_flag", "mean"),
                 uni_flag_rate=("C1_uni_flag", "mean"),
                 B1_cross_pairs_median=("B1_cross_pairs", "median"))
    if "C4_pass" in raw:
        c4 = raw.dropna(subset=["C4_pass"]).groupby(["scenario", "arm"], sort=False).agg(
            C4_n=("C4_pass", "size"), C4_pass_rate=("C4_pass", "mean"))
        summ = summ.join(c4)
    summ = summ.round(3).reset_index()
    summ.to_csv(os.path.join(OUT, f"planted_summary{tag}.csv"), index=False)
    with open(os.path.join(OUT, f"planted_summary{tag}.md"), "w") as fh:
        fh.write(summ.to_markdown(index=False))
    print(summ.to_string(index=False))
    print(f"\nsüre: {(time.time() - t0) / 60:.1f} dk", flush=True)


if __name__ == "__main__":
    main()
