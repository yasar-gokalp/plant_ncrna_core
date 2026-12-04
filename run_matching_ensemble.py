"""
run_matching_ensemble.py — Çekiliş topluluğu (ensemble) testi.

Her topluluk = 10 iadesiz eşleştirilmiş negatif çekilişi; her çekilişle bir model eğitilir,
skorlar (RF: olasılık, SVM: decision_function) ortalanır. Topluluk varyansını ölçmek için
--ensembles kadar BAĞIMSIZ topluluk kurulur (farklı tohum blokları).

Ath içi değerlendirme (sızıntısız):
  Dış 5-kat CV pozitif indeksleri üzerinden (homolog pozitifler aynı fold'da; bkz. ensemble_folds). Fold k'nın test seti = fold k pozitifleri +
  topluluktaki tüm çekilişlerde bu pozitiflerle eşleşmiş negatiflerin birleşimi (tekilleştirilmiş).
  Her çekiliş modeli, fold k dışındaki çiftleriyle eğitilir ve test negatif kümesindeki hiçbir
  transkript eğitimde kullanılmaz (aynı havuz transkripti başka bir çekilişte başka pozitife
  eşlenmiş olabilir).
Tür-dışı: topluluk tam veriyle eğitilir; Ath/domates/biber/pirinç RefSeq lncRNA'larında
  ortalama skor -> çağrı oranı -> Konum (topluluğun kendi Ath FPR/Sens'ine göre), GC Q1−Q4.

Öldürme kriteri (önceden): Dinük RF ve 3-mer SVM'de biber ve domates Konum'u, kurulan
toplulukların HEPSİNDE [-0.3, +0.3] içinde; Ath içi AUROC tek çekiliş ortalamasından
(dinük RF 0.76, 3-mer SVM 0.78) düşük olmamalı.

Çalıştırma (plant_ncrna_core kökünden):  python run_matching_ensemble.py [--ensembles 3 --size 10]
"""
import argparse
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import rematch_set_B_clean as RM
import run_cross_benchmark_rf_svm as R
import run_matching_stability as ST
from utils import homology_aware_kfold, load_fasta

if not os.environ.get("SHOW_WARNINGS"):
    warnings.filterwarnings("ignore")


def fit_score(mt, Xtr, ytr, Xte):
    return R.score(R.make_model(mt).fit(Xtr, ytr), Xte)


def ensemble_folds(pos):
    """Dış CV fold'ları: KFold(5, shuffle, 42); homolog pozitifler (12-mer >= 0.5) aynı fold'a alınır
    (öldürme testi B1). Homolog olmayan pozitiflerin fold'u önceki sürümle aynıdır."""
    return homology_aware_kfold(list(pos.seq), n_splits=5, seed=42)


def run_ensemble(pos, pool, seeds, queries, Fpos, draw_fn=None):
    draw_fn = draw_fn or ST.draw
    draws = [draw_fn(pos, pool, seed=s)[0] for s in seeds]
    Fneg = [R.features(d) for d in draws]
    n = len(pos)
    out = {}
    for m, (feat, mt) in ST.MODELS.items():
        # --- Ath içi sızıntısız topluluk CV ---
        ys, ss = [], []
        for tr_i, te_i in ensemble_folds(pos):
            te_neg_ids = sorted({d.id.iloc[i] for d in draws for i in te_i})
            te_neg_feat = {}
            for d, F in zip(draws, Fneg):
                for i in te_i:
                    te_neg_feat.setdefault(d.id.iloc[i], F[feat][i])
            Xte = np.vstack([Fpos[feat][te_i], np.array([te_neg_feat[t] for t in te_neg_ids])])
            yte = np.r_[np.ones(len(te_i)), np.zeros(len(te_neg_ids))]
            bad = set(te_neg_ids)
            sc = []
            for d, F in zip(draws, Fneg):
                keep_neg = np.array([i for i in tr_i if d.id.iloc[i] not in bad])
                Xtr = np.vstack([Fpos[feat][tr_i], F[feat][keep_neg]])
                ytr = np.r_[np.ones(len(tr_i)), np.zeros(len(keep_neg))]
                sc.append(fit_score(mt, Xtr, ytr, Xte))
            ys.append(yte)
            ss.append(np.mean(sc, axis=0))
        y, s = np.concatenate(ys), np.concatenate(ss)
        fpr, sens = ST.called(mt, s[y == 0]).mean(), ST.called(mt, s[y == 1]).mean()
        out[(m, "AUROC")] = roc_auc_score(y, s)
        out[(m, "FPR")], out[(m, "Sens")] = fpr, sens

        # --- tür-dışı ---
        models = [R.make_model(mt).fit(np.vstack([Fpos[feat], F[feat]]), np.r_[np.ones(n), np.zeros(n)])
                  for F in Fneg]
        train_seqs = pd.concat([pos.seq] + [d.seq for d in draws]).drop_duplicates()
        for sp, (qdf, qF, gcq) in queries.items():
            if (sp, "keep") not in out:
                out[(sp, "keep")] = ~R.leaked_mask(qdf.seq, train_seqs)
            keep = out[(sp, "keep")]
            qs = np.mean([R.score(mod, qF[feat]) for mod in models], axis=0)
            c = ST.called(mt, qs)[keep]
            out[(m, f"{sp} konum")] = (c.mean() - fpr) / (sens - fpr) if sens - fpr > 0.05 else np.nan
            g = gcq[keep]
            out[(m, f"{sp} GC Q1-Q4")] = c[g == 0].mean() - c[g == g.max()].mean()
    return {k: v for k, v in out.items() if k[1] != "keep"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ensembles", type=int, default=3)
    ap.add_argument("--size", type=int, default=10)
    ap.add_argument("--design", choices=["v1", "v2"], default="v1",
                    help="v1: 4 kovaryatta eşleştirme (yayımlanan). v2: önce bağlam×biyotip katmanında birebir, "
                         "sonra 4 kovaryat (öldürme testi C1/C1b sonrası; docs/kill_test_protocol.md)")
    a = ap.parse_args()

    cohort = pd.read_csv(RM.COHORT_CSV)
    cseq = {k: v.upper().replace("U", "T") for k, v in load_fasta(RM.COHORT_FA).items()}
    cohort["seq"] = cohort.id.map(cseq)
    pos = cohort[cohort.label == 1].reset_index(drop=True)
    Fpos = R.features(pos)
    pool = ST.build_pool(cohort)
    draw_fn, seed0, out_csv = ST.draw, 5000, "matching_ensemble_results.csv"
    if a.design == "v2":
        import annotation_context as AC
        ann = AC.load_annotation()
        pool, pos = AC.add_strata(pool, ann), AC.add_strata(pos, ann)
        draw_fn, seed0, out_csv = ST.draw_stratified, 7000, "matching_ensemble_v2_results.csv"
        print("v2 katmanları (pozitif | havuz):")
        print(pd.concat([pos.stratum.value_counts().rename("poz"), pool.stratum.value_counts().rename("havuz")],
                        axis=1).fillna(0).astype(int).to_string(), flush=True)
        bals = [ST.draw_stratified(pos, pool, seed=seed0 + i)[1] for i in range(a.size)]
        print("E0 çekiliş dengesi (ort / min p): " + " ".join(
            f"{c}={np.mean([b[c] for b in bals]):.2f}/{np.min([b[c] for b in bals]):.2f}" for c in ST.COVS) +
            f" | katman eşleşmesi min {min(b['katman_eşleşme'] for b in bals):.3f}", flush=True)

    queries = {}
    for sp, f in ST.QUERIES.items():
        q = pd.DataFrame(list(R.read_fasta(f).items()), columns=["id", "seq"])
        q = q[q.seq.str.len() >= 200].reset_index(drop=True)
        known = R.leaked_mask(q.seq, pd.Series(pool.attrs["known_pos"]))
        q = q[~known].reset_index(drop=True)
        print(f"Sorgu {sp}: {len(q)} dizi (bilinen fonksiyonel çıkarıldı: {known.sum()})", flush=True)
        gc = q.seq.map(lambda s: (s.count("G") + s.count("C")) / len(s))
        queries[sp] = (q, R.features(q), pd.qcut(gc, 4, labels=False).values)

    def one_ensemble(e):
        seeds = [seed0 + 100 * e + i for i in range(a.size)]   # v1: 5000+, v2: 7000+ (bağımsız)
        r = run_ensemble(pos, pool, seeds, queries, Fpos, draw_fn=draw_fn)
        r["topluluk"] = f"E{e}"
        return r

    # Topluluklar bağımsız tohumlarla: paralel ve sıralı koşu birebir aynı sonucu verir.
    from joblib import Parallel, delayed
    from utils import n_jobs
    rows = Parallel(n_jobs=min(n_jobs(), a.ensembles))(delayed(one_ensemble)(e) for e in range(a.ensembles))
    for e in range(a.ensembles):
        print(f"Topluluk E{e} tamam ({a.size} çekiliş)", flush=True)

    res = pd.DataFrame(rows).set_index("topluluk")
    nan_cols = [c for c in res.columns if res[c].isna().any()]
    print(f"NaN içeren metrik: {nan_cols if nan_cols else 'yok'}", flush=True)
    res.columns = pd.MultiIndex.from_tuples(res.columns)
    res.to_csv(out_csv)

    pd.set_option("display.width", 250)
    summ = []
    species = list(ST.QUERIES)
    for m in ST.MODELS:
        for metric in ["AUROC", "FPR", "Sens"] + [f"{s} konum" for s in species] + [f"{s} GC Q1-Q4" for s in species]:
            v = res[(m, metric)].astype(float)
            row = {"Model": m, "Metrik": metric,
                   "topluluklar": " ".join(f"{x:+.2f}" for x in v),
                   "ort ± SS": f"{v.mean():+.2f} ± {v.std():.2f}"}
            if "konum" in metric:
                row["[-0.3,0.3] içinde"] = f"{((v >= -0.3) & (v <= 0.3)).sum()}/{len(v)}"
            summ.append(row)
    print(f"\n=== TOPLULUK SONUÇLARI [{a.design}] ({a.ensembles} bağımsız topluluk × {a.size} çekiliş) ===")
    print(pd.DataFrame(summ).fillna("").to_string(index=False))
    print("\nKarşılaştırma için tek çekiliş (run_matching_stability): dinük RF AUROC 0.76±0.02, "
          "3-mer SVM 0.78±0.02; konum SS ~0.15–0.25")
    print(f"Kaydedildi: {out_csv}")


if __name__ == "__main__":
    main()
