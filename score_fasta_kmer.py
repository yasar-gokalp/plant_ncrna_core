"""
score_fasta_kmer.py — Dikot özgüllük testi: Set A Arabidopsis'te eğitilmiş modellerin,
etiketsiz (varsayılan olarak "doğrulanmamış") bir FASTA'ya ne oranda "fonksiyonel" dediğini ölçer.

Modeller: len+GC RF, Dinük RF, 3-mer SVM, 3-mer RF (+ varsa EVlncRNA-net skor CSV'si).
Referanslar (aynı eşikle):
  - Ath içi FPR: Ath negatiflerinin 5-kat gen-gruplu CV'de pozitif çağrılma oranı
  - Ath içi Sens: Ath pozitiflerinin pozitif çağrılma oranı
Sorgu FASTA'sı için:
  - Pozitif çağrı oranı (tümü ve uzunluk/GC'si Ath pozitiflerine eşlenmiş alt küme)
  - Set A pozitifleriyle >=%50 12-mer örtüşen sorgular (olası bilinen lncRNA) raporlanır ve oranlardan çıkarılır.

Eşikler: RF/EVlncRNA-net p>=0.5, SVM decision>=0.

--train setB: eşleştirilmiş Set B ile eğitir (Ath FPR/Sens referansı Set B'nin 5-kat birleşik-gruplu CV'sinden).

Çalıştırma (plant_ncrna_core kökünden):
  python score_fasta_kmer.py --fasta data/external/refseq/refseq_tomato/lnc_1000.fa --label "Domates HT lncRNA" \
      [--evnet data/external/refseq/refseq_tomato/lnc_1000_evnet.csv]
"""
import argparse
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold

import run_cross_benchmark_rf_svm as R

if not os.environ.get("SHOW_WARNINGS"):
    warnings.filterwarnings("ignore")


def lengc(seqs):
    return np.array([[len(s), (s.count("G") + s.count("C")) / max(len(s), 1)] for s in seqs])


def make(name):
    if name == "len+GC RF":
        return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42)
    return R.make_model("RF" if name.endswith("RF") else "SVM")


def called(name, s):
    return s >= (0.0 if name.endswith("SVM") else 0.5)


def feats(seqs):
    df = pd.DataFrame({"seq": list(seqs)})
    F = R.features(df)
    F["len+GC"] = lengc(df["seq"])
    return F


def normalize(F, Fbg):
    """Her özellik bloğunu arka planın ortalama/SS'sine göre z-skorla. len+GC'de uzunluk log10 alınır."""
    out = {}
    for k, X in F.items():
        B = Fbg[k]
        if k == "len+GC":
            X = np.column_stack([np.log10(X[:, 0]), X[:, 1]])
            B = np.column_stack([np.log10(B[:, 0]), B[:, 1]])
        mu, sd = B.mean(0), B.std(0)
        out[k] = (X - mu) / np.where(sd < 1e-9, 1.0, sd)
    return out


def matched_mask(q_lg, ref_lg, tol_len=0.15, tol_gc=0.02):
    """Sorgu dizisinin uzunluğu ve GC'si, en az bir Ath pozitifine +-%15 / +-0.02 yakınsa True."""
    out = []
    for L, g in q_lg:
        ok = np.any((np.abs(ref_lg[:, 0] - L) <= tol_len * ref_lg[:, 0]) & (np.abs(ref_lg[:, 1] - g) <= tol_gc))
        out.append(ok)
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--label", default="Sorgu")
    ap.add_argument("--evnet", default=None, help="score_fasta_evlncrnanet.py çıktısı (opsiyonel)")
    ap.add_argument("--evnet-athcv", default=None, help="cross_species_evlncrnanet_athcv.csv (opsiyonel FPR referansı)")
    ap.add_argument("--min-len", type=int, default=200)
    ap.add_argument("--train", choices=["setA_ath", "setB"], default="setA_ath",
                    help="setA_ath: Set A Arabidopsis (eşleştirilmemiş negatifler); "
                         "setB: 84 eşleştirilmiş çift (birleşik gruplar)")
    ap.add_argument("--no-exclude", action="store_true",
                    help="Set A pozitifleriyle örtüşen sorguları çıkarma (bilinen pozitifleri test etmek için)")
    ap.add_argument("--ref-neg-ids", default=None,
                    help="Opsiyonel: FPR'ı yalnız bu id'lerdeki negatiflerde de raporla (ör. Ath HT lncRNA listesi)")
    ap.add_argument("--normalize", action="store_true",
                    help="Tür-göreli özellikler: her set kendi türünün arka plan transkriptlerine göre z-skorlanır")
    ap.add_argument("--train-bg", default=os.path.join(R.REFSEQ_DIR, "refseq_ath", "bg_2000.fa"),
                    help="Eğitim türünün (Ath) arka plan FASTA'sı (--normalize ile)")
    ap.add_argument("--query-bg", default=None, help="Sorgu türünün arka plan FASTA'sı (--normalize ile zorunlu)")
    ap.add_argument("--query-labels", default=None,
                    help="Opsiyonel CSV (id,label): sorgu etiketliyse AUROC [%%95 GA] raporlanır")
    a = ap.parse_args()
    if a.normalize and not a.query_bg:
        ap.error("--normalize için --query-bg gerekli")

    A = R.load_set_A()
    if a.train == "setA_ath":
        Aa = A[(A["species"] == "Arabidopsis thaliana").values].reset_index(drop=True)
    else:
        Aa = R.load_set_B()
    ya, ga = Aa["label"].values, Aa["group"].values
    FA = feats(Aa["seq"])
    ref_ids = set(open(a.ref_neg_ids).read().split()) if a.ref_neg_ids else None
    ref_mask = Aa["id"].isin(ref_ids).values & (ya == 0) if ref_ids else None
    print(f"Eğitim seti: {a.train} ({ya.sum()} poz / {(1 - ya).sum()} neg satır)")

    q = {k: v for k, v in R.read_fasta(a.fasta).items() if len(v) >= a.min_len}
    qids, qseqs = list(q), list(q.values())
    FQ = feats(qseqs)

    known = np.zeros(len(qseqs), bool) if a.no_exclude else R.leaked_mask(qseqs, A.loc[A["label"] == 1, "seq"])
    # Eğitim setiyle örtüşen sorgular her durumda çıkarılır (sızıntı)
    known |= R.leaked_mask(qseqs, Aa["seq"])
    keep = ~known
    ref_lg = lengc(Aa.loc[ya == 1, "seq"])
    mm = matched_mask(FQ["len+GC"], ref_lg) & keep

    print(f"{a.label}: {len(qids)} dizi (>= {a.min_len} nt) | medyan uzunluk {np.median(FQ['len+GC'][:, 0]):.0f}, "
          f"ort GC {FQ['len+GC'][:, 1].mean():.3f}")
    print(f"Ath pozitifleri: medyan uzunluk {np.median(ref_lg[:, 0]):.0f}, ort GC {ref_lg[:, 1].mean():.3f}")
    print(f"Çıkarılan (eğitim setiyle{'' if a.no_exclude else ' veya Set A pozitifleriyle'} >=%50 örtüşen): {known.sum()} | uzunluk/GC eşlenmiş alt küme: {mm.sum()}")

    if a.normalize:
        tb = list(R.read_fasta(a.train_bg).values())
        qb = list(R.read_fasta(a.query_bg).values())
        FA = normalize(FA, feats(tb))
        FQ_n = normalize(FQ, feats(qb))
        print(f"Normalizasyon: eğitim arka planı {len(tb)} dizi (ort GC {lengc(tb)[:, 1].mean():.3f}), "
              f"sorgu arka planı {len(qb)} dizi (ort GC {lengc(qb)[:, 1].mean():.3f})")
    else:
        FQ_n = FQ
    qlab = None
    if a.query_labels:
        ql = pd.read_csv(a.query_labels).set_index("id")["label"]
        qlab = np.array([ql.get(i, np.nan) for i in qids], dtype=float)

    gcq = pd.qcut(FQ["len+GC"][:, 1], 4, labels=False, duplicates="drop")
    rows, out = [], pd.DataFrame({"id": qids, "length": FQ["len+GC"][:, 0], "gc": FQ["len+GC"][:, 1],
                                  "known_overlap": known, "lenGC_matched": mm})
    for name, feat in {"len+GC RF": "len+GC", "Dinük RF": "Dinük(16)", "3-mer SVM": "3-mer(64)",
                       "3-mer RF": "3-mer(64)"}.items():
        X = FA[feat]
        oof = np.zeros(len(ya))
        for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=42).split(X, ya, ga):
            oof[te] = R.score(make(name).fit(X[tr], ya[tr]), X[te])
        s = R.score(make(name).fit(X, ya), FQ_n[feat])
        out[name] = s
        r = row(name, called(name, oof[ya == 0]).mean(), called(name, oof[ya == 1]).mean(),
                called(name, s), keep, mm)
        r["Ath içi AUROC"] = f"{R.roc_auc_score(ya, oof):.3f}"
        c = called(name, s)
        r["GC Q1→Q4"] = f"{c[keep & (gcq == 0)].mean():.2f}→{c[keep & (gcq == gcq.max())].mean():.2f}"
        if qlab is not None:
            lm = keep & ~np.isnan(qlab)
            if len(set(qlab[lm])) == 2:
                lo, hi = R.boot_ci(qlab[lm], s[lm])
                r["Sorgu AUROC"] = f"{R.roc_auc_score(qlab[lm], s[lm]):.3f} [{lo:.2f}-{hi:.2f}]"
        if ref_mask is not None and ref_mask.any():
            r["FPR (ref id'ler)"] = f"{called(name, oof[ref_mask]).mean():.2f} (n={ref_mask.sum()})"
        rows.append(r)

    if a.evnet:
        ev = pd.read_csv(a.evnet).set_index("id").reindex(qids)
        s = ev["prob"].values
        out["EVlncRNA-net"] = s
        fpr = sens = np.nan
        if a.evnet_athcv:
            ref = pd.read_csv(a.evnet_athcv)
            fpr = (ref.loc[ref.label == 0, "prob"] >= 0.5).mean()
            sens = (ref.loc[ref.label == 1, "prob"] >= 0.5).mean()
        rows.append(row("EVlncRNA-net", fpr, sens, s >= 0.5, keep, mm))

    res = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(f"\n=== {a.label}: 'fonksiyonel' çağrı oranları (eğitim: {a.train}{', tür-normalize' if a.normalize else ''}) ===")
    print(res.to_string(index=False))
    stem = a.fasta.rsplit(".", 1)[0] + ("" if a.train == "setA_ath" else "_trainB") + ("_norm" if a.normalize else "")
    out.to_csv(stem + "_kmer_scores.csv", index=False)
    res.to_csv(stem + "_call_rates.csv", index=False)
    print(f"\nKaydedildi: {stem}_kmer_scores.csv, {stem}_call_rates.csv")


def row(name, fpr, sens, calls, keep, mm):
    def pct(x):
        return "—" if (isinstance(x, float) and np.isnan(x)) else f"{x:.2f}"
    rate = calls[keep].mean()
    # Konum: 0 = sorgu, eğitim negatifleri gibi çağrılıyor; 1 = eğitim pozitifleri gibi çağrılıyor
    pos = (rate - fpr) / (sens - fpr) if (not np.isnan(fpr) and sens - fpr > 0.05) else np.nan
    return {"Model": name, "FPR (ref)": pct(fpr), "Sens (ref)": pct(sens),
            "Konum 0=neg,1=poz": pct(pos),
            "Sorgu çağrı oranı": f"{calls[keep].mean():.2f} ({calls[keep].sum()}/{keep.sum()})",
            "Eşlenmiş altküme": f"{calls[mm].mean():.2f} ({calls[mm].sum()}/{mm.sum()})" if mm.sum() else "n/a"}


if __name__ == "__main__":
    main()
