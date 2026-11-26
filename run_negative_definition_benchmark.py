"""
run_negative_definition_benchmark.py - Compare 3 negative control definitions (N1, N2a, N2b)
against the same 84 Arabidopsis thaliana functional lncRNA positives (Set B) using RF and RBF-SVM.

Conditions (84 positives vs 84 negatives each):
  - N1  : Set B matched Araport11 ncRNA controls (84 rows, 75 merged groups via utils.merged_groups)
  - N2a : Set A Arabidopsis thaliana HT lncRNA negatives (Araport11 biotype == 'lncRNA'),
          filtered for 0 locus / 12-mer (>= 0.5) overlap with Set B positives, 84 sampled (seed=42)
  - N2b : Set A Arabidopsis thaliana mRNA negatives (Araport11 biotype == 'protein_coding'),
          filtered for 0 locus / 12-mer (>= 0.5) overlap with Set B positives, 84 sampled (seed=42)
"""

import itertools
import os
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from utils import clean_id, load_fasta, merged_groups

SET_A_DIR = "/home/yasar/Desktop/EVlncRNA_net/EVLncRNA-net/dataset/plant"
SET_A_GROUPS = "data/raw/set_A_groups.csv"
SET_B_CSV = "data/raw/strictly_matched_cohort.csv"
SET_B_FASTA = "data/raw/cohort_84_pairs.fa"
GFF_PATH = "data/raw/Araport11.gff3"
OUT_CSV = "negative_definition_benchmark_results.csv"

K_LEAK = 12
LEAK_T = 0.5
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


def kmer_set(seq, k=K_LEAK):
    if len(seq) < k:
        return set()
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def has_overlap_with_positives(seq, pos_ksets, pos_inv, threshold=LEAK_T):
    ks = kmer_set(seq)
    if not ks:
        return False
    counts = Counter()
    for km in ks:
        if km in pos_inv:
            for idx in pos_inv[km]:
                counts[idx] += 1
    len_ks = len(ks)
    for idx, shared in counts.items():
        if shared / max(1, min(len_ks, len(pos_ksets[idx]))) >= threshold:
            return True
    return False


def kfreq(seq, idx_map, k):
    v = np.zeros(len(idx_map), dtype=float)
    n = max(len(seq) - k + 1, 1)
    for i in range(len(seq) - k + 1):
        j = idx_map.get(seq[i:i + k])
        if j is not None:
            v[j] += 1.0
    return v / n


def extract_features(seqs):
    return {
        "Dinük(16)": np.array([kfreq(s, K2_IDX, 2) for s in seqs]),
        "3-mer(64)": np.array([kfreq(s, K3_IDX, 3) for s in seqs]),
    }


def make_model(name):
    if name == "RF":
        return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=SEED)
    return make_pipeline(
        StandardScaler(),
        SVC(kernel="rbf", probability=True, class_weight="balanced", random_state=SEED),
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


def seq_stats(seqs):
    lens = [len(s) for s in seqs]
    gcs = [(s.count("G") + s.count("C")) / max(len(s), 1) for s in seqs]
    return np.mean(lens), np.median(lens), np.mean(gcs)


def main():
    # 1. Load Set B (N1) and fixed 84 positives
    cohort_b = pd.read_csv(SET_B_CSV)
    seqs_b = {k: v.replace("U", "T") for k, v in load_fasta(SET_B_FASTA).items()}
    cohort_b["seq"] = cohort_b["id"].map(seqs_b)

    pos_df = cohort_b[cohort_b["label"] == 1].reset_index(drop=True)
    assert len(pos_df) == N_SAMPLE
    pos_loci = set(pos_df["locus"].str.upper())

    pos_ksets = [kmer_set(s) for s in pos_df["seq"]]
    pos_inv = defaultdict(list)
    for idx, ks in enumerate(pos_ksets):
        for km in ks:
            pos_inv[km].append(idx)

    # 2. Load Set A Arabidopsis negatives and classify biotypes via Araport11.gff3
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

    def filter_pool(df_pool):
        keep = []
        locus_ex, kmer_ex = 0, 0
        for _, r in df_pool.iterrows():
            if r["group"].upper() in pos_loci:
                locus_ex += 1
                keep.append(False)
            elif has_overlap_with_positives(r["seq"], pos_ksets, pos_inv):
                kmer_ex += 1
                keep.append(False)
            else:
                keep.append(True)
        return df_pool[keep].reset_index(drop=True), locus_ex, kmer_ex

    clean_n2a, n2a_loc_ex, n2a_km_ex = filter_pool(raw_n2a)
    clean_n2b, n2b_loc_ex, n2b_km_ex = filter_pool(raw_n2b)

    print("=" * 78)
    print("NEGATIVE POOL SUMMARY (Set A Arabidopsis thaliana negatives vs 84 Set B pos)")
    print("=" * 78)
    print(f"N2a (HT lncRNA)      : raw={len(raw_n2a):3d} | excluded: locus={n2a_loc_ex}, 12-mer={n2a_km_ex} | clean pool={len(clean_n2a):3d} -> sampled {N_SAMPLE}")
    print(f"N2b (mRNA / coding)  : raw={len(raw_n2b):3d} | excluded: locus={n2b_loc_ex}, 12-mer={n2b_km_ex} | clean pool={len(clean_n2b):3d} -> sampled {N_SAMPLE}")

    rng = np.random.default_rng(SEED)
    samp_n2a_idx = rng.choice(len(clean_n2a), size=N_SAMPLE, replace=False)
    samp_n2b_idx = rng.choice(len(clean_n2b), size=N_SAMPLE, replace=False)

    neg_n2a = clean_n2a.iloc[samp_n2a_idx].reset_index(drop=True)
    neg_n2b = clean_n2b.iloc[samp_n2b_idx].reset_index(drop=True)

    # Sequence covariate stats (length & GC)
    p_len, p_med, p_gc = seq_stats(pos_df["seq"])
    print("\nSequence Length & GC Summary:")
    print(f"  Positives (84)       : mean len={p_len:7.1f} (med={p_med:6.1f}), mean GC={p_gc:.4f}")
    for cname, nseqs in [
        ("N1  (Matched ncRNA)", cohort_b.loc[cohort_b["label"] == 0, "seq"]),
        ("N2a (HT lncRNA)    ", neg_n2a["seq"]),
        ("N2b (mRNA)         ", neg_n2b["seq"]),
    ]:
        ml, md, mg = seq_stats(nseqs)
        print(f"  {cname}: mean len={ml:7.1f} (med={md:6.1f}), mean GC={mg:.4f}")

    # 3. Assemble the 3 conditions
    conditions = [
        (
            "N1 (Matched ncRNA)",
            cohort_b["seq"].tolist(),
            cohort_b["label"].values,
            merged_groups(cohort_b, n_pairs=N_SAMPLE),
        ),
        (
            "N2a (HT lncRNA)",
            pos_df["seq"].tolist() + neg_n2a["seq"].tolist(),
            np.array([1] * N_SAMPLE + [0] * N_SAMPLE),
            np.array(pos_df["locus"].tolist() + neg_n2a["group"].tolist()),
        ),
        (
            "N2b (mRNA)",
            pos_df["seq"].tolist() + neg_n2b["seq"].tolist(),
            np.array([1] * N_SAMPLE + [0] * N_SAMPLE),
            np.array(pos_df["locus"].tolist() + neg_n2b["group"].tolist()),
        ),
    ]

    # Verify zero cross-class group overlap in N2a and N2b
    for cname, seqs, y, groups in conditions:
        if cname != "N1 (Matched ncRNA)":
            pos_g = set(groups[y == 1])
            neg_g = set(groups[y == 0])
            assert len(pos_g & neg_g) == 0, f"Cross-class group overlap in {cname}"

    # 4. Run 5-fold StratifiedGroupKFold (seed=42) for RF and RBF-SVM
    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    boot_rng = np.random.default_rng(SEED)
    rows = []

    for cname, seqs, y, groups in conditions:
        feats = extract_features(seqs)
        n_groups = len(np.unique(groups))
        for fname in ("Dinük(16)", "3-mer(64)"):
            X = feats[fname]
            for mname in ("RF", "SVM"):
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
                rows.append({
                    "Koşul": cname,
                    "Grup": n_groups,
                    "Özellik": fname,
                    "Model": mname,
                    "5-Fold AUROC (ort ± SS)": f"{np.mean(fold_aucs):.4f} ± {np.std(fold_aucs):.4f}",
                    "Pooled OOF AUROC [%95 GA]": f"{pooled:.4f} [{lo:.4f}, {hi:.4f}]",
                })

    res_df = pd.DataFrame(rows)
    res_df.to_csv(OUT_CSV, index=False)

    print("\n" + "=" * 96)
    print("NEGATIVE DEFINITION BENCHMARK (84 Fixed Set B Positives | 5-Fold StratifiedGroupKFold, seed=42)")
    print("=" * 96)
    print(res_df.to_string(index=False))
    print("=" * 96)
    print(f"Saved: {OUT_CSV}")


if __name__ == "__main__":
    main()
