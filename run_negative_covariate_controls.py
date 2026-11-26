"""
run_negative_covariate_controls.py - Two fast covariate controls for the negative-definition benchmark:
  1. Covariate-Only RF (length + GC) on N1, N2a, N2b (exact same 84+84 splits as run_negative_definition_benchmark.py)
  2. Length-matched N2a (N2a_len_matched): 1-to-1 optimal without-replacement matching from the 140 clean N2a
     HT lncRNAs (excluding AT1G26218.1), trimmed to max balanced pair count with Mann-Whitney U p >= 0.05,
     evaluated with Covariate-Only RF, Dinük(16) RF/SVM, and 3-mer(64) RF/SVM.
"""

import itertools
import os
import re
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import mannwhitneyu
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from utils import clean_id, load_fasta, merged_groups

warnings.filterwarnings("ignore")

SET_A_DIR = "/home/yasar/Desktop/EVlncRNA_net/EVLncRNA-net/dataset/plant"
SET_A_GROUPS = "data/raw/set_A_groups.csv"
SET_B_CSV = "data/raw/strictly_matched_cohort.csv"
SET_B_FASTA = "data/raw/cohort_84_pairs.fa"
GFF_PATH = "data/raw/Araport11.gff3"
OUT_CSV = "negative_covariate_controls_results.csv"

N_SAMPLE = 84
SEED = 42
N_BOOT = 1000

K2 = ["".join(p) for p in itertools.product("ACGT", repeat=2)]
K3 = ["".join(p) for p in itertools.product("ACGT", repeat=3)]
K2_IDX = {m: i for i, m in enumerate(K2)}
K3_IDX = {m: i for i, m in enumerate(K3)}


def read_set_a_fasta(path):
    seqs, cur = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                h = line[1:].split()[0]
                parts = h.split("|")
                cur = parts[3] if len(parts) >= 4 else h
                seqs[cur] = []
            else:
                seqs[cur].append(line.upper())
    return {k: "".join(v).replace("U", "T") for k, v in seqs.items()}


def parse_gff3_biotypes(gff_path):
    tx_bio, gene_bio = {}, {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            ftype, attr = parts[2], parts[8]
            m_id = re.search(r"ID=([^;]+)", attr)
            m_bio = re.search(r"biotype=([^;]+)", attr)
            if m_id:
                cid = clean_id(m_id.group(1))
                b = m_bio.group(1) if m_bio else ftype
                if ftype in ("gene", "ncRNA_gene"):
                    gene_bio[cid] = b
                elif ftype not in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR", "chromosome"):
                    tx_bio[cid] = b
    return tx_bio, gene_bio


def seq_len_gc(seqs):
    arr = np.zeros((len(seqs), 2), dtype=float)
    for i, s in enumerate(seqs):
        l = len(s)
        arr[i, 0] = l
        arr[i, 1] = (s.count("G") + s.count("C")) / max(l, 1)
    return arr


def kfreq(seq, idx_map, k):
    v = np.zeros(len(idx_map), dtype=float)
    n = max(len(seq) - k + 1, 1)
    for i in range(len(seq) - k + 1):
        j = idx_map.get(seq[i:i + k])
        if j is not None:
            v[j] += 1.0
    return v / n


def make_model(name):
    if name == "RF":
        return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=SEED)
    return make_pipeline(
        StandardScaler(),
        SVC(kernel="rbf", class_weight="balanced", random_state=SEED),
    )


def score_model(model, X):
    if hasattr(model, "decision_function") and not isinstance(model, RandomForestClassifier):
        return model.decision_function(X)
    return model.predict_proba(X)[:, 1]


def boot_ci(y, scores, rng):
    y, scores = np.asarray(y), np.asarray(scores)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    vals = []
    for _ in range(N_BOOT):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals.append(roc_auc_score(y[idx], scores[idx]))
    return np.percentile(vals, [2.5, 97.5])


def eval_cv(X, y, groups, mname, sgkf, boot_rng):
    oof = np.zeros(len(y), dtype=float)
    fold_aucs = []
    for tr, te in sgkf.split(X, y, groups):
        assert not (set(groups[tr]) & set(groups[te]))
        m = make_model(mname).fit(X[tr], y[tr])
        s = score_model(m, X[te])
        oof[te] = s
        fold_aucs.append(roc_auc_score(y[te], s))
    pooled = roc_auc_score(y, oof)
    lo, hi = boot_ci(y, oof, boot_rng)
    return np.mean(fold_aucs), np.std(fold_aucs), pooled, lo, hi


def main():
    # Load Set B (N1) & fixed 84 positives
    cohort_b = pd.read_csv(SET_B_CSV)
    seqs_b = {k: v.replace("U", "T") for k, v in load_fasta(SET_B_FASTA).items()}
    cohort_b["seq"] = cohort_b["id"].map(seqs_b)
    pos_df = cohort_b[cohort_b["label"] == 1].reset_index(drop=True)

    # Load Set A Arabidopsis negatives
    set_a_seqs = {}
    for split in ("train", "test"):
        set_a_seqs.update(read_set_a_fasta(os.path.join(SET_A_DIR, f"plant_{split}.fa")))

    set_a = pd.read_csv(SET_A_GROUPS)
    ath_neg = set_a[(set_a["label"] == 0) & (set_a["species"] == "Arabidopsis thaliana")].copy()
    ath_neg["seq"] = ath_neg["id"].map(set_a_seqs)

    tx_bio, gene_bio = parse_gff3_biotypes(GFF_PATH)
    ath_neg["biotype"] = [
        tx_bio.get(r["id"]) or gene_bio.get(r["group"]) or "unknown"
        for _, r in ath_neg.iterrows()
    ]

    raw_n2a = ath_neg[ath_neg["biotype"] == "lncRNA"].reset_index(drop=True)
    raw_n2b = ath_neg[ath_neg["biotype"] == "protein_coding"].reset_index(drop=True)

    # Exact same seed=42 sampling as run_negative_definition_benchmark.py
    rng = np.random.default_rng(SEED)
    neg_n2a = raw_n2a.iloc[rng.choice(len(raw_n2a), size=N_SAMPLE, replace=False)].reset_index(drop=True)
    neg_n2b = raw_n2b.iloc[rng.choice(len(raw_n2b), size=N_SAMPLE, replace=False)].reset_index(drop=True)

    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    boot_rng = np.random.default_rng(SEED)

    # ------------------------------------------------------------------
    # PART 1: Covariate-Only RF (length + GC) on N1, N2a, N2b
    # ------------------------------------------------------------------
    base_conditions = [
        ("N1 (Matched ncRNA)", cohort_b["seq"].tolist(), cohort_b["label"].values, merged_groups(cohort_b, n_pairs=N_SAMPLE)),
        ("N2a (HT lncRNA)", pos_df["seq"].tolist() + neg_n2a["seq"].tolist(), np.array([1]*N_SAMPLE + [0]*N_SAMPLE),
         np.array(pos_df["locus"].tolist() + neg_n2a["group"].tolist())),
        ("N2b (mRNA)", pos_df["seq"].tolist() + neg_n2b["seq"].tolist(), np.array([1]*N_SAMPLE + [0]*N_SAMPLE),
         np.array(pos_df["locus"].tolist() + neg_n2b["group"].tolist())),
    ]

    rows = []
    for cname, seqs, y, groups in base_conditions:
        X_cov = seq_len_gc(seqs)
        fm, fs, po, lo, hi = eval_cv(X_cov, y, groups, "RF", sgkf, boot_rng)
        rows.append({
            "Koşul": cname,
            "Çift/Grup": f"{len(y)//2} / {len(np.unique(groups))}",
            "Özellik": "Kovaryat(len+GC)",
            "Model": "RF",
            "5-Fold AUROC (ort ± SS)": f"{fm:.4f} ± {fs:.4f}",
            "Pooled OOF AUROC [%95 GA]": f"{po:.4f} [{lo:.4f}, {hi:.4f}]",
        })

    # ------------------------------------------------------------------
    # PART 2: Length-Matched N2a (from 140 clean N2a excluding AT1G26218.1)
    # ------------------------------------------------------------------
    clean140 = raw_n2a[raw_n2a["id"] != "AT1G26218.1"].reset_index(drop=True)
    assert len(clean140) == 140

    pos_lens = np.array([len(s) for s in pos_df["seq"]], dtype=float)
    neg_lens = np.array([len(s) for s in clean140["seq"]], dtype=float)

    # Optimal 1-to-1 without-replacement assignment minimizing sum of |len_pos - len_neg|
    cost = np.abs(pos_lens[:, None] - neg_lens[None, :])
    r_ind, c_ind = linear_sum_assignment(cost)
    pairs = sorted(
        [(int(r), int(c), float(cost[r, c])) for r, c in zip(r_ind, c_ind)],
        key=lambda x: x[2],  # smallest length difference first
    )

    # Full 84-pair balance check
    p_len_84 = mannwhitneyu([pos_lens[r] for r, _, _ in pairs], [neg_lens[c] for _, c, _ in pairs]).pvalue
    print(f"N2a_len_matched (all 84 optimal 1-to-1 pairs): length Mann-Whitney p = {p_len_84:.4f}")

    # Trim worst-matched pairs until Mann-Whitney U p >= 0.05
    kept_pairs = list(pairs)
    while len(kept_pairs) > 20:
        pl = [pos_lens[r] for r, _, _ in kept_pairs]
        nl = [neg_lens[c] for _, c, _ in kept_pairs]
        pval = mannwhitneyu(pl, nl).pvalue
        if pval >= 0.05:
            break
        kept_pairs.pop()  # drop largest length gap

    n_bal = len(kept_pairs)
    bal_pos_seqs = [pos_df["seq"].iloc[r] for r, _, _ in kept_pairs]
    bal_neg_seqs = [clean140["seq"].iloc[c] for _, c, _ in kept_pairs]
    bal_seqs = bal_pos_seqs + bal_neg_seqs
    bal_y = np.array([1] * n_bal + [0] * n_bal)
    # Pair-aware grouping (each matched pair stays in the same fold; all loci are unique)
    bal_groups = np.array(list(range(n_bal)) + list(range(n_bal)))

    X_bal_cov = seq_len_gc(bal_seqs)
    p_len_bal = mannwhitneyu(X_bal_cov[:n_bal, 0], X_bal_cov[n_bal:, 0]).pvalue
    p_gc_bal = mannwhitneyu(X_bal_cov[:n_bal, 1], X_bal_cov[n_bal:, 1]).pvalue
    max_gap = kept_pairs[-1][2]

    print(
        f"N2a_len_matched (balanced max pairs = {n_bal}/84, max |Δlen| = {max_gap:.0f} nt):\n"
        f"  Length: Pos mean={X_bal_cov[:n_bal,0].mean():.1f} (med={np.median(X_bal_cov[:n_bal,0]):.1f}) "
        f"| Neg mean={X_bal_cov[n_bal:,0].mean():.1f} (med={np.median(X_bal_cov[n_bal:,0]):.1f}) | MW p={p_len_bal:.4f}\n"
        f"  GC    : Pos mean={X_bal_cov[:n_bal,1].mean():.4f} | Neg mean={X_bal_cov[n_bal:,1].mean():.4f} | MW p={p_gc_bal:.4f}"
    )

    X_bal_k2 = np.array([kfreq(s, K2_IDX, 2) for s in bal_seqs])
    X_bal_k3 = np.array([kfreq(s, K3_IDX, 3) for s in bal_seqs])

    for fname, X_mat, models in [
        ("Kovaryat(len+GC)", X_bal_cov, ("RF",)),
        ("Dinük(16)", X_bal_k2, ("RF", "SVM")),
        ("3-mer(64)", X_bal_k3, ("RF", "SVM")),
    ]:
        for mname in models:
            fm, fs, po, lo, hi = eval_cv(X_mat, bal_y, bal_groups, mname, sgkf, boot_rng)
            rows.append({
                "Koşul": f"N2a_len_matched ({n_bal} çift)",
                "Çift/Grup": f"{n_bal} / {n_bal}",
                "Özellik": fname,
                "Model": mname,
                "5-Fold AUROC (ort ± SS)": f"{fm:.4f} ± {fs:.4f}",
                "Pooled OOF AUROC [%95 GA]": f"{po:.4f} [{lo:.4f}, {hi:.4f}]",
            })

    res_df = pd.DataFrame(rows)
    res_df.to_csv(OUT_CSV, index=False)
    print("\n" + "=" * 102)
    print("COVARIATE & LENGTH-MATCHED N2a CONTROLS (5-Fold StratifiedGroupKFold, seed=42)")
    print("=" * 102)
    print(res_df.to_string(index=False))
    print("=" * 102)
    print(f"Saved: {OUT_CSV}")


if __name__ == "__main__":
    main()
