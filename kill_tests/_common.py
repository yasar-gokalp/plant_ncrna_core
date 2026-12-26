"""
_common.py — Öldürme testleri (docs/kill_test_protocol.md) için ortak yardımcılar.

- Repo kökünü sys.path'e ekler ve çalışma dizinini köke alır (betikler `python kill_tests/x.py` ile çalışır).
- Negatif havuzu (run_matching_stability.build_pool) bir kez kurar ve cache/kt_pool.pkl'ye yazar.
  Havuz girdileri (Araport11, Set A, EVLncRNAs) değişirse cache/ klasörünü silin.
- Tohumlar protokoldeki/yayımlanmış betiklerdekiyle aynı: topluluk 5000+100e+i, stabilite 1000+i.
- record(): sonucu results/kill_tests/summary.csv'ye ekler (test, sonuç, detay, commit, zaman).
"""
import datetime
import os
import pickle
import subprocess
import sys
import warnings
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)
if not os.environ.get("SHOW_WARNINGS"):
    warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import rematch_set_B_clean as RM  # noqa: E402
import run_cross_benchmark_rf_svm as R  # noqa: E402
import run_matching_stability as ST  # noqa: E402
from utils import load_fasta  # noqa: E402

# Onbellek yeri: PNC_CACHE_DIR ayarlıysa oraya (slurm/env.sh bunu $PNC_SCRATCH altına koyar),
# yoksa repo icindeki cache/ klasorune. TRUBA'da $HOME kotasi kucuk oldugu icin scratch tercih edilir.
CACHE = os.environ.get("PNC_CACHE_DIR") or os.path.join(ROOT, "cache")
RES = os.path.join(ROOT, "results", "kill_tests")
os.makedirs(CACHE, exist_ok=True)
os.makedirs(RES, exist_ok=True)

# Tasarım: KT_DESIGN=v1 (yayımlanan, 4 kovaryat) | v2 (bağlam×biyotip katmanı + 4 kovaryat)
DESIGN = os.environ.get("KT_DESIGN", "v1")
assert DESIGN in ("v1", "v2"), "KT_DESIGN v1 ya da v2 olmalı"
_SEED0 = 5000 if DESIGN == "v1" else 7000
ENS_SEEDS = {e: [_SEED0 + 100 * e + i for i in range(10)] for e in range(3)}
BASE_CSV = os.path.join(ROOT, "results", "matching_ensemble_results.csv" if DESIGN == "v1"
                        else "matching_ensemble_v2_results.csv")
STAB_SEEDS = [1000 + i for i in range(10)]
LEAK_T = 0.5


def load_cohort():
    cohort = pd.read_csv(RM.COHORT_CSV)
    cseq = {k: v.upper().replace("U", "T") for k, v in load_fasta(RM.COHORT_FA).items()}
    cohort["seq"] = cohort.id.map(cseq)
    assert cohort.seq.notna().all(), "kohort FASTA'sında eksik id var"
    pos = cohort[cohort.label == 1].reset_index(drop=True)
    return cohort, pos


def load_pool(cohort):
    f = os.path.join(CACHE, "kt_pool.pkl")
    if os.path.exists(f):
        pool, known = pickle.load(open(f, "rb"))
        print(f"[cache] havuz {f} dosyasından okundu ({len(pool)} lokus)", flush=True)
    else:
        pool = ST.build_pool(cohort)
        known = list(pool.attrs["known_pos"])
        pickle.dump((pool, known), open(f, "wb"))
    pool.attrs["known_pos"] = known
    if DESIGN == "v2":
        import annotation_context as AC
        pool = AC.add_strata(pool, AC.load_annotation())
        pool.attrs["known_pos"] = known
    print(f"[tasarım] {DESIGN}", flush=True)
    return pool


_POS_STRATA = {}


def ensemble_draws(pos, pool, e):
    if DESIGN == "v2":
        import annotation_context as AC
        if "stratum" not in pos.columns:
            key = tuple(pos.id)
            if key not in _POS_STRATA:
                _POS_STRATA[key] = AC.add_strata(pos, AC.load_annotation())
            pos = _POS_STRATA[key]
        return [ST.draw_stratified(pos, pool, seed=s)[0] for s in ENS_SEEDS[e]]
    return [ST.draw(pos, pool, seed=s)[0] for s in ENS_SEEDS[e]]


def load_queries(pool, species=("ath", "tomato", "pepper", "rice")):
    """Boru hattıyla aynı: >=200 nt, bilinen fonksiyonel (Set A poz + EVLncRNAs) ile örtüşenler çıkarılır."""
    out = {}
    known_pos = pd.Series(pool.attrs["known_pos"])
    for sp in species:
        q = pd.DataFrame(list(R.read_fasta(ST.QUERIES[sp]).items()), columns=["id", "seq"])
        q = q[q.seq.str.len() >= 200].reset_index(drop=True)
        known = R.leaked_mask(q.seq, known_pos)
        out[sp] = q[~known].reset_index(drop=True)
        print(f"Sorgu {sp}: {len(out[sp])} dizi (bilinen çıkarıldı: {int(known.sum())})", flush=True)
    return out


def shared_kmers(seqs, k=12):
    """Her dizi çifti için ortak k-mer sayısı (seyrek). Dönüş: (kmer kümeleri, [Counter j->ortak])."""
    ks = [{s[i:i + k] for i in range(len(s) - k + 1)} for s in seqs]
    idx = defaultdict(list)
    for i, kk in enumerate(ks):
        for m in kk:
            idx[m].append(i)
    shared = [Counter() for _ in seqs]
    for i, kk in enumerate(ks):
        c = shared[i]
        for m in kk:
            for j in idx[m]:
                if j != i:
                    c[j] += 1
    return ks, shared


def containment(c, ki, kj):
    """İki yönlü maksimum containment (protokolde katı tanım)."""
    return max(c / max(1, len(ki)), c / max(1, len(kj)))


def git_stamp(root=None):
    """Sonucu üreten koda işaret eden commit damgası (denetim bulgusu H4).

    Son ek kuralları:
      -dirty      : izlenen bir .py dosyasında commitlenmemiş değişiklik var
      -untracked  : repoda hiç izlenmeyen (ve .gitignore'da olmayan) bir .py dosyası var

    `-untracked` şart: `git diff HEAD` YALNIZ izlenen dosyaları görür, yeni eklenmiş bir betiği
    görmez. O yüzden eski hali, kodu HEAD'de bulunmayan bir betiğin ürettiği sonucu "temiz"
    damgalıyordu — yeni bir test betiğinin ilk koşusu her zaman bu durumdadır.
    """
    root = root or ROOT
    try:
        commit = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=root, text=True,
                                         stderr=subprocess.DEVNULL).strip()
        if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "*.py"], cwd=root,
                          stderr=subprocess.DEVNULL).returncode != 0:
            commit += "-dirty"
        untracked = subprocess.check_output(["git", "ls-files", "--others", "--exclude-standard", "--", "*.py"],
                                            cwd=root, text=True, stderr=subprocess.DEVNULL).strip()
        if untracked:
            commit += "-untracked"
        return commit
    except Exception:
        return "?"


def record(test, passed, detail):
    commit = git_stamp()
    test = test if DESIGN == "v1" else f"[v2] {test}"
    row = pd.DataFrame([{"test": test, "sonuc": "GEÇTİ" if passed else "KALDI", "detay": detail,
                         "commit": commit, "zaman": datetime.datetime.now().isoformat(timespec="seconds")}])
    f = os.path.join(RES, "summary.csv")
    row.to_csv(f, mode="a", header=not os.path.exists(f), index=False)
    print(f"\n### {test}: {'GEÇTİ' if passed else 'KALDI'} — {detail}", flush=True)


# ======================= Blok C/D ortak çekirdeği =======================
def kmer_feats(name):
    """name: 'Dinük(16)' | '3-mer(64)' -> df -> X"""
    return lambda df: R.features(df)[name]


def ensemble_oof(pos, draws, feat_fn, mt, folds, label_flip=None, train_tf=None, test_tf=None):
    """Yayımlanan run_matching_ensemble.run_ensemble Ath içi CV'sinin birebir yeniden uygulaması.
    Dönüş: test satırları (id, y, s, fold). Ek seçenekler (varsayılan: kapalı = yayımlanan davranış):
      label_flip: uzunluk n bool dizi; True olan çiftlerde etiketler çift içinde yer değiştirir (C4 null)
      train_tf / test_tf: diziye uygulanacak dönüşüm (C5 kırpma)."""
    def fx(df, tf):
        return feat_fn(df.assign(seq=df.seq.map(tf)) if tf else df)
    Xpos, Xneg = fx(pos, train_tf), [fx(d, train_tf) for d in draws]
    Xpos_te = fx(pos, test_tf) if test_tf else (Xpos if not train_tf else fx(pos, None))
    Xneg_te = [fx(d, test_tf) for d in draws] if test_tf else (Xneg if not train_tf else [fx(d, None) for d in draws])
    flip = None if label_flip is None else np.asarray(label_flip, bool)
    rows = []
    for k, (tr_i, te_i) in enumerate(folds):
        te_neg, te_feat, te_pair = [], {}, {}
        for d, X in zip(draws, Xneg_te):
            for i in te_i:
                t = d.id.iloc[i]
                if t not in te_feat:
                    te_feat[t], te_pair[t] = X[i], i
        te_neg = sorted(te_feat)
        Xte = np.vstack([Xpos_te[te_i], np.array([te_feat[t] for t in te_neg])])
        if flip is None:
            yte = np.r_[np.ones(len(te_i)), np.zeros(len(te_neg))]
        else:
            yte = np.r_[np.where(flip[te_i], 0, 1), np.array([1 if flip[te_pair[t]] else 0 for t in te_neg])]
        bad, sc = set(te_neg), []
        for d, X in zip(draws, Xneg):
            keep = np.array([i for i in tr_i if d.id.iloc[i] not in bad], dtype=int)
            Xtr = np.vstack([Xpos[tr_i], X[keep]])
            ytr = (np.r_[np.ones(len(tr_i)), np.zeros(len(keep))] if flip is None
                   else np.r_[np.where(flip[tr_i], 0, 1), np.where(flip[keep], 1, 0)])
            sc.append(R.score(R.make_model(mt).fit(Xtr, ytr), Xte))
        s = np.mean(sc, axis=0)
        ids = list(pos.id.iloc[te_i]) + te_neg
        rows += [{"id": t, "y": int(y), "s": float(v), "fold": k} for t, y, v in zip(ids, yte, s)]
    return pd.DataFrame(rows)


def published_folds(pos):
    import run_matching_ensemble as ME
    return ME.ensemble_folds(pos)


def validate_core(pos, pool):
    """Çekirdek, yayımlanan topluluk AUROC'unu (Dinük RF, E0) birebir vermezse durur."""
    from sklearn.metrics import roc_auc_score
    base = pd.read_csv(BASE_CSV, header=[0, 1], index_col=0)
    o = ensemble_oof(pos, ensemble_draws(pos, pool, 0), kmer_feats("Dinük(16)"), "RF", published_folds(pos))
    a, b = roc_auc_score(o.y, o.s), float(base.loc["E0", ("Dinük RF", "AUROC")])
    print(f"Çekirdek doğrulaması [{DESIGN}] (Dinük RF E0): {a:.12f} vs yayımlanan {b:.12f}", flush=True)
    if abs(a - b) > 1e-9:
        raise SystemExit("Çekirdek yayımlanan sonucu vermiyor -> test geçersiz, durduruldu")
    return o


MODELS3 = {"Dinük RF": ("Dinük(16)", "RF"), "3-mer RF": ("3-mer(64)", "RF"), "3-mer SVM": ("3-mer(64)", "SVM")}


def cached_oof(pos, pool, model, e):
    """Yayımlanan ayarla OOF skorları (önbellekli): cache/oof_<model>_E<e>.csv"""
    f = os.path.join(CACHE, f"oof_{DESIGN}_{model.replace(' ', '_').replace('-', '')}_E{e}.csv")
    if os.path.exists(f):
        return pd.read_csv(f)
    feat, mt = MODELS3[model]
    o = ensemble_oof(pos, ensemble_draws(pos, pool, e), kmer_feats(feat), mt, published_folds(pos))
    o.to_csv(f, index=False)
    return o


def boot_auc_ci(y, s, groups, n_boot=2000, seed=42):
    """Grup (id) bazlı bootstrap ile AUROC %95 GA."""
    from sklearn.metrics import roc_auc_score
    y, s, groups = np.asarray(y), np.asarray(s), np.asarray(groups)
    rng = np.random.default_rng(seed)
    gs = np.unique(groups)
    mem = {g: np.where(groups == g)[0] for g in gs}
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([mem[g] for g in rng.choice(gs, len(gs))])
        if len(set(y[idx])) == 2:
            vals.append(roc_auc_score(y[idx], s[idx]))
    return np.percentile(vals, [2.5, 97.5])


def load_annotation():
    import annotation_context as AC
    return AC.load_annotation()


def genomic_context(ids, ann):
    import annotation_context as AC
    return AC.genomic_context(ids, ann)
