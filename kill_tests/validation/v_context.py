"""
v_context.py — Genomik bağlam / anotasyon kısayolu için bilerek eklenen kusur simülasyonu (S4).

Soru: Gerçek kohortta pozitifler kontrollerden genomik bağlamda (intergenik %79 vs %43) ve Araport11
biyotipinde (çoğu "ncRNA") ayrışıyor; C1 (geniş kovaryat) bunu 0.84 AUROC ile yakaladı. Peki
  (1) Tool 1'in geniş kovaryat kontrolü bu kısayolu güvenilir şekilde yakalıyor mu?
  (2) Bağlam/biyotip farkı TEK BAŞINA dinükleotid modelinde sahte bir "dizi sinyali" üretiyor mu?
      Üretiyorsa gerçek 0.71'in ne kadarı bağlamdan gelebilir?
  (3) C2/C1b tabakalı analizleri (yalnız intergenik, yalnız ncRNA) sahte sinyali gideriyor mu?

S4: pozitifler havuzdan, GERÇEK pozitiflerin bağlam × biyotip dağılımı birebir kopyalanarak rastgele
seçilir (bağlam içinde dizi seçimi rastgele, yani bilinçli dizi sinyali yok). Negatifler Tool 1 v1
eşleştirmesi (4 kovaryat; bağlam eşlenmez) — gerçek kohortla aynı kurulum.
Aynı ölçümler gerçek kohortta da aynı fonksiyonlarla hesaplanır.

Çalıştırma: python kill_tests/validation/v_context.py [--reps 30] [--jobs 2]
Çıktı: results/validation/context_raw.csv, context_summary.md
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v_planted as V  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

C = V.C
CTX_COLS = ["log_uzaklık", "yakın_kodlayan", "bio_ncRNA", "krom", "iplik_n", "loc_end0"]


def add_context(df, ann):
    ctx = C.genomic_context(pd.Series(df.id.unique()), ann).drop_duplicates("id").set_index("id")
    d = df.join(ctx[["bağlam", "uzaklık", "biyotip", "kromozom", "iplik"]], on="id")
    d["yakın_kodlayan"] = (d.bağlam != "intergenik").astype(int)
    d["log_uzaklık"] = np.log10(d.uzaklık.fillna(1e7) + 1)
    d["bio_ncRNA"] = (d.biyotip.astype(str) == "ncRNA").astype(int)
    d["krom"] = d.kromozom.map({"1": 1, "2": 2, "3": 3, "4": 4, "5": 5}).fillna(0)
    d["iplik_n"] = (d.iplik == "+").astype(int)
    d["loc_end0"] = d.locus.astype(str).str[-1].eq("0").astype(int)
    return d


def strat_auc(y, s, mask, rng):
    if mask.sum() < 10 or y[mask].min() == y[mask].max():
        return np.nan, np.nan
    a = V.fast_auc(y[mask], s[mask])
    lo, _ = V.boot_ci(y[mask], s[mask], rng)
    return a, lo


def audit_ctx(df, seed):
    rng = np.random.default_rng(seed)
    y = df.label.values
    groups = V.merged_groups(df, n_pairs=len(df) // 2)
    s = V.oof_scores(V.dinuc(df.seq), y, groups, seed)
    a = V.fast_auc(y, s)
    lo, _ = V.boot_ci(y, s, rng, groups)
    sc = V.oof_scores(df[CTX_COLS + ["exon_count", "isoform_count"]].values.astype(float), y, groups, seed)
    ca = V.fast_auc(y, sc)
    clo, chi = V.boot_ci(y, sc, rng, groups)
    inter = (df.bağlam == "intergenik").values
    nc = (df.bio_ncRNA == 1).values
    ia, ilo = strat_auc(y, s, inter, rng)
    na, nlo = strat_auc(y, s, nc, rng)
    ina, inlo = strat_auc(y, s, inter & nc, rng)
    return {"dinuc_auc": a, "dinuc_lo": lo, "V2_3_signal": lo > 0.5,
            "ctx_auc": ca, "C1broad_flag": not (clo <= 0.5 <= chi),
            "inter_auc": ia, "inter_lo": ilo, "inter_signal": ilo > 0.5 if ilo == ilo else np.nan,
            "ncRNA_auc": na, "ncRNA_lo": nlo,
            "inter_nc_auc": ina, "inter_nc_lo": inlo,
            "inter_nc_signal": inlo > 0.5 if inlo == inlo else np.nan,
            "pos_inter": inter[y == 1].mean(), "neg_inter": inter[y == 0].mean(),
            "n_inter": f"{(inter & (y == 1)).sum()}/{(inter & (y == 0)).sum()}",
            "n_ncRNA": f"{(nc & (y == 1)).sum()}/{(nc & (y == 0)).sum()}",
            "n_inter_nc": f"{(inter & nc & (y == 1)).sum()}/{(inter & nc & (y == 0)).sum()}"}


def s4(pool, real_pos, seed):
    rng = np.random.default_rng(seed)
    cells = real_pos.groupby(["bağlam", "biyotip"]).size()
    parts = []
    for (b, t), n in cells.items():
        cand = pool[(pool.bağlam == b) & (pool.biyotip == t)]
        parts.append(cand.iloc[rng.choice(len(cand), min(n, len(cand)), replace=False)])
    pos = pd.concat(parts).reset_index(drop=True)
    rest = pool[~pool.locus.isin(pos.locus)].reset_index(drop=True)
    neg, _ = V.ST.draw(pos, rest, seed)
    if "bağlam" not in neg.columns:
        neg = neg[["id"]].merge(pool, on="id", how="left")
    df = pd.concat([pos.assign(label=1), neg.assign(label=0)], ignore_index=True)
    return audit_ctx(df, seed)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=None, help="paralel iş (varsayılan: PNC_N_JOBS / SLURM_CPUS_PER_TASK / 2)")
    a = ap.parse_args()
    from utils import n_jobs
    a.jobs = a.jobs or n_jobs(2)
    os.environ.setdefault("VP_BOOT", "group")
    ann = C.load_annotation()
    cohort, _ = C.load_cohort()
    pool = C.load_pool(cohort)
    pool = add_context(pool[pool.length >= 200].reset_index(drop=True), ann)
    real = add_context(cohort[["id", "seq", "locus"] + V.COVS + ["label"]].reset_index(drop=True), ann)
    real_pos = real[real.label == 1]
    n_cells = real_pos.groupby(["bağlam", "biyotip"]).size()
    print("gerçek pozitif bağlam x biyotip:\n", n_cells.to_string(), flush=True)
    print("havuzda karşılık gelen hücre boyutları:\n",
          pool.groupby(["bağlam", "biyotip"]).size().reindex(n_cells.index).to_string(), flush=True)

    sim = Parallel(n_jobs=a.jobs, verbose=5)(delayed(s4)(pool, real_pos, 30_000 + r) for r in range(a.reps))
    sim = pd.DataFrame(sim).assign(kaynak="S4 bağlam kısayolu (dizi sinyali yok)")
    rl = pd.DataFrame([audit_ctx(real, 20_000 + r) for r in range(10)]).assign(kaynak="gerçek kohort")
    raw = pd.concat([sim, rl], ignore_index=True)
    raw.to_csv(os.path.join(V.OUT, "context_raw.csv"), index=False)
    agg = raw.groupby("kaynak", sort=False).agg(
        n=("dinuc_auc", "size"), poz_intergenik=("pos_inter", "median"), neg_intergenik=("neg_inter", "median"),
        bağlam_AUROC=("ctx_auc", "median"), C1geniş_bayrak=("C1broad_flag", "mean"),
        dinük_AUROC=("dinuc_auc", "median"), dinük_sinyal_oranı=("V2_3_signal", "mean"),
        n_intergenik_poz_neg=("n_inter", "first"), n_ncRNA_poz_neg=("n_ncRNA", "first"),
        n_inter_ncRNA_poz_neg=("n_inter_nc", "first"),
        intergenik_AUROC=("inter_auc", "median"), intergenik_sinyal=("inter_signal", "mean"),
        ncRNA_AUROC=("ncRNA_auc", "median"),
        inter_ncRNA_AUROC=("inter_nc_auc", "median"), inter_ncRNA_sinyal=("inter_nc_signal", "mean"),
    ).round(3).reset_index()
    md = agg.T.to_markdown(headers="firstrow") if hasattr(agg, "to_markdown") else agg.T.to_string()
    s4d = sim.dinuc_auc.values
    real_med = rl.dinuc_auc.median()
    tail = (f"\n\nS4'te gerçek dinükleotid medyanına ({real_med:.3f}) ulaşan tekrar: {(s4d >= real_med).sum()}/{len(s4d)}; "
            f"S4 en yüksek {s4d.max():.3f}.\n")
    open(os.path.join(V.OUT, "context_summary.md"), "w").write(md + tail)
    print(md + tail)


if __name__ == "__main__":
    main()
