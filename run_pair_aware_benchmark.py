import itertools
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score

from utils import load_fasta, merged_groups, resolve_cohort_fasta


def extract_kmer_matrices(cohort, tx_seqs):
    """Extract normalized 2-mer, 3-mer, and 4-mer frequency matrices."""
    bases = ['A', 'C', 'G', 'T']
    kmers_2 = [''.join(p) for p in itertools.product(bases, repeat=2)]
    kmers_3 = [''.join(p) for p in itertools.product(bases, repeat=3)]
    kmers_4 = [''.join(p) for p in itertools.product(bases, repeat=4)]

    k2_map = {k: i for i, k in enumerate(kmers_2)}
    k3_map = {k: i for i, k in enumerate(kmers_3)}
    k4_map = {k: i for i, k in enumerate(kmers_4)}

    mat_2, mat_3, mat_4 = [], [], []
    for tid in cohort['id']:
        seq = tx_seqs.get(tid, "").replace('U', 'T')

        # 2-mer
        c2 = np.zeros(16, dtype=float)
        t2 = max(len(seq) - 1, 1)
        for i in range(len(seq) - 1):
            k = seq[i:i+2]
            if k in k2_map:
                c2[k2_map[k]] += 1.0
        mat_2.append(c2 / t2)

        # 3-mer
        c3 = np.zeros(64, dtype=float)
        t3 = max(len(seq) - 2, 1)
        for i in range(len(seq) - 2):
            k = seq[i:i+3]
            if k in k3_map:
                c3[k3_map[k]] += 1.0
        mat_3.append(c3 / t3)

        # 4-mer
        c4 = np.zeros(256, dtype=float)
        t4 = max(len(seq) - 3, 1)
        for i in range(len(seq) - 3):
            k = seq[i:i+4]
            if k in k4_map:
                c4[k4_map[k]] += 1.0
        mat_4.append(c4 / t4)

    return np.array(mat_2), np.array(mat_3), np.array(mat_4)


def evaluate_pair_aware(X_mat, y, pair_groups, sgkf, name):
    aucs = []
    for train_idx, test_idx in sgkf.split(X_mat, y, groups=pair_groups):
        rf = RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42)
        rf.fit(X_mat[train_idx], y[train_idx])
        probs = rf.predict_proba(X_mat[test_idx])[:, 1]
        aucs.append(roc_auc_score(y[test_idx], probs))
    print(f"{name:<35} -> AUROC: {np.mean(aucs):.4f} ± {np.std(aucs):.4f}")
    return aucs


def main():
    print("[1/4] Loading cohort data and reference sequences...")
    cohort = pd.read_csv('data/raw/strictly_matched_cohort.csv')
    fasta_path = resolve_cohort_fasta()
    tx_seqs = load_fasta(fasta_path)

    # Assign pair identifiers: first 84 positives match 1:1 with subsequent 84 controls
    n_pairs = len(cohort) // 2
    cohort['pair_id'] = list(range(n_pairs)) + list(range(n_pairs))

    X_cov = cohort[['length', 'gc', 'exon_count', 'isoform_count']].values
    X_k2, X_k3, X_k4 = extract_kmer_matrices(cohort, tx_seqs)
    y = cohort['label'].values
    cohort['seq'] = [tx_seqs.get(t, "").replace('U', 'T') for t in cohort['id']]  # homolog çiftler birleşsin (B1)
    pair_groups = merged_groups(cohort, n_pairs=n_pairs)
    print(f"Merged pair-aware CV groups: {len(np.unique(pair_groups))} independent groups (from {n_pairs} pairs)")

    print("\n" + "="*75)
    print("1. PAIR-AWARE BENCHMARK: StratifiedGroupKFold (5-Fold)")
    print("   (Matched pairs and shared controls are constrained to the same fold)")
    print("="*75)

    sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=42)

    evaluate_pair_aware(X_cov, y, pair_groups, sgkf, "Covariate-Only (Pair-Aware)")
    evaluate_pair_aware(X_k2, y, pair_groups, sgkf, "Dinucleotide (16 feat)")
    evaluate_pair_aware(X_k3, y, pair_groups, sgkf, "3-mer Baseline (64 feat)")
    evaluate_pair_aware(X_k4, y, pair_groups, sgkf, "4-mer Baseline (256 feat)")

    # Label permutation control (within-pair label flipping)
    print("\n" + "="*75)
    print("2. LABEL PERMUTATION NULL CONTROL (Within-Pair Shuffling, 100 Iterations)")
    print("="*75)
    perm_aucs = []
    np.random.seed(42)
    for _ in range(100):
        y_perm = y.copy()
        # Swap labels within each matched pair with 50% probability
        for p in range(n_pairs):
            if np.random.rand() > 0.5:
                idx_pos = p
                idx_neg = p + n_pairs
                y_perm[idx_pos], y_perm[idx_neg] = y_perm[idx_neg], y_perm[idx_pos]

        fold_aucs = []
        for train_idx, test_idx in sgkf.split(X_cov, y_perm, groups=pair_groups):
            rf = RandomForestClassifier(n_estimators=50, max_depth=4, random_state=42)
            rf.fit(X_cov[train_idx], y_perm[train_idx])
            probs = rf.predict_proba(X_cov[test_idx])[:, 1]
            fold_aucs.append(roc_auc_score(y_perm[test_idx], probs))
        perm_aucs.append(np.mean(fold_aucs))

    print(f"Permuted Covariate Baseline AUROC (Theoretical Null ~0.50): {np.mean(perm_aucs):.4f} ± {np.std(perm_aucs):.4f}")
    print("="*75)


if __name__ == "__main__":
    main()
