"""
rematch_set_B_clean.py - Clean the 2 mislabeled negative controls (AT2G42388.1, AT4G30975.3)
in Set B (strictly_matched_cohort.csv & cohort_84_pairs.fa) by rematching Pair 36 and Pair 75
without replacement from an EVLncRNAs-free Araport11 ncRNA/lncRNA pool.
"""

import os
import re
import shutil
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import ks_2samp, mannwhitneyu
from sklearn.preprocessing import StandardScaler

from utils import clean_id, load_fasta

GFF_PATH = "data/raw/Araport11.gff3"
FASTA_PATH = "data/raw/araport11_tx.fa"
COHORT_CSV = "data/raw/strictly_matched_cohort.csv"
COHORT_FA = "data/raw/cohort_84_pairs.fa"
SET_A_DIR = "/home/yasar/Desktop/EVlncRNA_net/EVLncRNA-net/dataset/plant"

TARGET_BAD_NEGS = {"AT2G42388.1", "AT4G30975.3"}
K = 12
OVERLAP_T = 0.5


def load_set_a_positives():
    pos_seqs = []
    for split in ("train", "test"):
        fa = os.path.join(SET_A_DIR, f"plant_{split}.fa")
        lab = os.path.join(SET_A_DIR, f"plant_{split}_label")
        with open(fa) as f:
            lines = [l.strip() for l in f if l.strip()]
        with open(lab) as f:
            labels = [int(x) for x in f.read().split()]
        for i, y in enumerate(labels):
            if y == 1:
                seq = lines[2 * i + 1].upper().replace("U", "T")
                pos_seqs.append(seq)
    return pos_seqs


def kmer_set(seq, k=K):
    if len(seq) < k:
        return set()
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def build_kmer_index(seqs, k=K):
    ksets = [kmer_set(s, k) for s in seqs]
    inv = defaultdict(list)
    for idx, ks in enumerate(ksets):
        for km in ks:
            inv[km].append(idx)
    return ksets, inv


def has_kmer_overlap(seq, ref_ksets, ref_inv, threshold=OVERLAP_T, k=K):
    ks = kmer_set(seq, k)
    if not ks:
        return False
    counts = Counter()
    for km in ks:
        if km in ref_inv:
            for r_idx in ref_inv[km]:
                counts[r_idx] += 1
    len_ks = len(ks)
    for r_idx, shared in counts.items():
        denom = max(1, min(len_ks, len(ref_ksets[r_idx])))
        if shared / denom >= threshold:
            return True
    return False


def parse_gff3(gff_path):
    tx_biotype = {}
    tx_to_gene = {}
    gene_to_txs = defaultdict(set)
    exon_counts = defaultdict(int)

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            ftype, attr = parts[2], parts[8]
            m_id = re.search(r"ID=([^;]+)", attr)
            m_parent = re.search(r"Parent=([^;]+)", attr)
            m_bio = re.search(r"biotype=([^;]+)", attr)

            tid = clean_id(m_id.group(1)) if m_id else None
            btype = m_bio.group(1) if m_bio else ftype

            if ftype not in ["exon", "CDS", "five_prime_UTR", "three_prime_UTR", "chromosome", "gene", "ncRNA_gene"]:
                if tid:
                    tx_biotype[tid] = btype
                    if m_parent:
                        gid = clean_id(m_parent.group(1).split(",")[0])
                        tx_to_gene[tid] = gid
                        gene_to_txs[gid].add(tid)
            elif ftype == "exon" and m_parent:
                for p in m_parent.group(1).split(","):
                    exon_counts[clean_id(p)] += 1

    return tx_biotype, tx_to_gene, gene_to_txs, exon_counts


def main():
    print("[1/5] Loading cohort, Araport11 GFF3/FASTA, and Set A positives...")
    cohort = pd.read_csv(COHORT_CSV)
    n_pairs = len(cohort) // 2
    old_cohort_seqs = load_fasta(COHORT_FA)
    tx_seqs = load_fasta(FASTA_PATH)
    tx_biotype, tx_to_gene, gene_to_txs, exon_counts = parse_gff3(GFF_PATH)
    set_a_pos_seqs = load_set_a_positives()
    set_a_pos_exact = set(set_a_pos_seqs)
    ref_ksets, ref_inv = build_kmer_index(set_a_pos_seqs, k=K)

    print(f"      Araport11 FASTA transcripts: {len(tx_seqs)} | Set A positives: {len(set_a_pos_seqs)}")

    # Identify target pairs to replace
    target_pairs = []
    for p in range(n_pairs):
        neg_id = cohort.loc[p + n_pairs, "id"]
        if neg_id in TARGET_BAD_NEGS:
            target_pairs.append(p)
    assert len(target_pairs) == 2, f"Expected 2 target pairs, found {target_pairs}"
    print(f"      Target pairs to rematch: {[(p, cohort.loc[p, 'id'], cohort.loc[p + n_pairs, 'id']) for p in target_pairs]}")

    # Build exclusion sets
    pos_b_loci = set(cohort.loc[cohort["label"] == 1, "locus"].values)
    kept_neg_loci = {
        cohort.loc[p + n_pairs, "locus"]
        for p in range(n_pairs)
        if p not in target_pairs
    }
    bad_neg_loci = {cohort.loc[p + n_pairs, "locus"] for p in target_pairs}

    # Find all Araport11 ncRNA/lncRNA loci that overlap Set A positives (exact or 12-mer >= 0.5)
    print("[2/5] Filtering clean Araport11 ncRNA/lncRNA negative candidate pool...")
    ncrna_tids = [
        tid for tid, btype in tx_biotype.items()
        if ("ncRNA" in btype or "lnc" in btype) and tid in tx_seqs
    ]

    set_a_overlap_loci = set()
    for tid in ncrna_tids:
        seq = tx_seqs[tid].replace("U", "T")
        gid = tx_to_gene.get(tid, tid.split(".")[0])
        if seq in set_a_pos_exact or has_kmer_overlap(seq, ref_ksets, ref_inv):
            set_a_overlap_loci.add(gid)

    excluded_loci = pos_b_loci | kept_neg_loci | bad_neg_loci | set_a_overlap_loci

    clean_rows = []
    seen_loci = set()
    for tid in ncrna_tids:
        gid = tx_to_gene.get(tid, tid.split(".")[0])
        if gid in excluded_loci or gid in seen_loci:
            continue
        seen_loci.add(gid)
        seq = tx_seqs[tid].replace("U", "T")
        l = len(seq)
        gc = (seq.count("G") + seq.count("C")) / max(l, 1)
        ex = exon_counts.get(tid, 1)
        iso = len(gene_to_txs.get(gid, [tid]))
        clean_rows.append({
            "id": tid,
            "length": l,
            "gc": gc,
            "exon_count": ex,
            "isoform_count": iso,
            "locus": gid,
            "label": 0,
        })

    pool_df = pd.DataFrame(clean_rows)
    print(f"      Total Araport11 ncRNA/lncRNA transcripts: {len(ncrna_tids)}")
    print(f"      Excluded loci: Set B pos={len(pos_b_loci)}, kept Set B neg={len(kept_neg_loci)}, Set A overlap={len(set_a_overlap_loci)}")
    print(f"      Clean without-replacement candidate pool: {len(pool_df)} unique loci")

    # Standardize covariates and pick optimal distinct pair for target_pairs
    print("[3/5] Rematching Pair 36 and Pair 75 without replacement...")
    features = ["length", "gc", "exon_count", "isoform_count"]
    scaler = StandardScaler()
    X_pool = scaler.fit_transform(pool_df[features].values)

    p0, p1 = target_pairs
    X_t0 = scaler.transform(cohort.loc[[p0], features].values)[0]
    X_t1 = scaler.transform(cohort.loc[[p1], features].values)[0]

    d0 = np.linalg.norm(X_pool - X_t0, axis=1)
    d1 = np.linalg.norm(X_pool - X_t1, axis=1)

    top0 = np.argsort(d0)[:5]
    top1 = np.argsort(d1)[:5]

    best_pair = None
    best_dist = float("inf")
    for i0 in top0:
        for i1 in top1:
            if i0 == i1:
                continue
            if pool_df.loc[i0, "locus"] == pool_df.loc[i1, "locus"]:
                continue
            tot = d0[i0] + d1[i1]
            if tot < best_dist:
                best_dist = tot
                best_pair = (i0, i1)

    sel_map = {p0: pool_df.loc[best_pair[0]], p1: pool_df.loc[best_pair[1]]}
    for p in target_pairs:
        old_neg = cohort.loc[p + n_pairs]
        pos_row = cohort.loc[p]
        new_neg = sel_map[p]
        dist = d0[best_pair[0]] if p == p0 else d1[best_pair[1]]
        print(f"      Pair {p} (Pos {pos_row['id']} | len={pos_row['length']}, gc={pos_row['gc']:.4f}, ex={pos_row['exon_count']}, iso={pos_row['isoform_count']}):")
        print(f"        OLD NEG: {old_neg['id']} (len={old_neg['length']}, gc={old_neg['gc']:.4f}, ex={old_neg['exon_count']}, iso={old_neg['isoform_count']})")
        print(f"        NEW NEG: {new_neg['id']} (len={new_neg['length']}, gc={new_neg['gc']:.4f}, ex={new_neg['exon_count']}, iso={new_neg['isoform_count']}, dist={dist:.4f})")

    # Backup original files (.bak) without overwriting existing backups
    print("[4/5] Backing up originals (.bak) and saving updated Set B cohort...")
    if not os.path.exists(COHORT_CSV + ".bak"):
        shutil.copy2(COHORT_CSV, COHORT_CSV + ".bak")
        print(f"      Backup created: {COHORT_CSV}.bak")
    if not os.path.exists(COHORT_FA + ".bak"):
        shutil.copy2(COHORT_FA, COHORT_FA + ".bak")
        print(f"      Backup created: {COHORT_FA}.bak")

    new_cohort = cohort.copy()
    for p in target_pairs:
        new_neg = sel_map[p]
        for col in ["id", "length", "gc", "exon_count", "isoform_count", "locus", "label"]:
            new_cohort.loc[p + n_pairs, col] = new_neg[col]

    new_cohort.to_csv(COHORT_CSV, index=False)

    # Write updated cohort_84_pairs.fa (preserve original sequences for unchanged IDs)
    with open(COHORT_FA, "w") as f:
        for tid in new_cohort["id"]:
            seq = old_cohort_seqs.get(tid) or tx_seqs[tid]
            f.write(f">{tid}\n{seq.upper()}\n")

    # Verify 0 label conflicts with Set A positives
    print("[5/5] Verifying 0 label conflicts with Set A positives & covariate balance...")
    new_fa_seqs = load_fasta(COHORT_FA)
    conflicts = []
    for idx, row in new_cohort[new_cohort["label"] == 0].iterrows():
        tid = row["id"]
        seq = new_fa_seqs[tid].replace("U", "T")
        if seq in set_a_pos_exact or has_kmer_overlap(seq, ref_ksets, ref_inv):
            conflicts.append(tid)

    print(f"      Label conflicts (Set B neg vs Set A pos, exact or 12-mer >= 0.5): {len(conflicts)}")
    assert len(conflicts) == 0, f"Conflicts remain: {conflicts}"

    print("\n" + "=" * 72)
    print("COVARIATE BALANCE (NEW 84 MATCHED PAIRS)")
    print("=" * 72)
    for feat in features:
        p_vals = new_cohort.loc[new_cohort["label"] == 1, feat]
        n_vals = new_cohort.loc[new_cohort["label"] == 0, feat]
        _, p_mw = mannwhitneyu(p_vals, n_vals)
        _, p_ks = ks_2samp(p_vals, n_vals)
        print(
            f"{feat:<15}: Pos Mean={p_vals.mean():<8.4f} | Neg Mean={n_vals.mean():<8.4f} | "
            f"Mann-Whitney p={p_mw:.4f} | KS p={p_ks:.4f}"
        )
    print("=" * 72)


if __name__ == "__main__":
    main()
