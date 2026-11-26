import os
import numpy as np

# Harici (repoda izlenmeyen) veriler için merkezi yollar. Ortam değişkeniyle değiştirilebilir.
EXTERNAL_DIR = os.environ.get("PNC_EXTERNAL", "data/external")
SET_A_DIR = os.environ.get("SET_A_DIR", os.path.join(EXTERNAL_DIR, "evlncrna_net_plant"))
REFSEQ_DIR = os.environ.get("REFSEQ_DIR", os.path.join(EXTERNAL_DIR, "refseq"))


def clean_id(raw_id):
    """Normalize transcript/gene identifiers from FASTA headers, GFF3, or CSV tables."""
    return str(raw_id).split()[0].replace('transcript:', '').replace('gene:', '').strip()


def resolve_cohort_fasta(
    primary='data/raw/araport11_tx.fa',
    fallback='data/raw/cohort_84_pairs.fa',
):
    """Return the full Araport11 FASTA if present, otherwise fall back to the frozen cohort FASTA."""
    if os.path.exists(primary):
        return primary
    if os.path.exists(fallback):
        return fallback
    raise FileNotFoundError(
        f"Neither '{primary}' nor fallback '{fallback}' was found."
    )


def load_fasta(fasta_path):
    """Load a FASTA file into a {cleaned_id: uppercase_sequence} dictionary."""
    tx_seqs = {}
    curr_id, curr_seq = None, []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if curr_id:
                    tx_seqs[curr_id] = "".join(curr_seq).upper()
                curr_id = clean_id(line[1:])
                curr_seq = []
            else:
                curr_seq.append(line)
        if curr_id:
            tx_seqs[curr_id] = "".join(curr_seq).upper()
    return tx_seqs


def merged_groups(cohort, n_pairs=84):
    """Merge matched pairs sharing the same negative transcript (or locus) via Union-Find."""
    parent = list(range(n_pairs))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    seen_id = {}
    seen_locus = {}
    has_locus = 'locus' in cohort.columns
    for i in range(len(cohort)):
        p = i % n_pairs
        tid = cohort['id'].iloc[i]
        if tid in seen_id:
            union(p, seen_id[tid])
        else:
            seen_id[tid] = p
        if has_locus:
            loc = cohort['locus'].iloc[i]
            if loc in seen_locus:
                union(p, seen_locus[loc])
            else:
                seen_locus[loc] = p

    roots = [find(i % n_pairs) for i in range(len(cohort))]
    unique_roots = {r: idx for idx, r in enumerate(sorted(set(roots)))}
    return np.array([unique_roots[r] for r in roots])
