import os
from collections import Counter, defaultdict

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


def homology_groups(seqs, k=12, t=0.5):
    """Dizileri, iki yönlü 12-mer containment >= t olanları birleştirerek (Union-Find) gruplar.
    Öldürme testi B1: farklı lokuslardaki homolog diziler CV'de ayrı fold'lara düşmemeli."""
    n = len(seqs)
    ks = [{s[i:i + k] for i in range(len(s) - k + 1)} for s in seqs]
    idx = defaultdict(list)
    for i, kk in enumerate(ks):
        for m in kk:
            idx[m].append(i)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, kk in enumerate(ks):
        c = Counter(j for m in kk for j in idx[m] if j > i)
        for j, sh in c.items():
            if max(sh / max(1, len(kk)), sh / max(1, len(ks[j]))) >= t:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[rj] = ri
    roots = [find(i) for i in range(n)]
    lab = {r: g for g, r in enumerate(dict.fromkeys(roots))}
    return np.array([lab[r] for r in roots])


def homology_aware_kfold(seqs, n_splits=5, seed=42):
    """KFold(shuffle, seed) ile aynı atama; yalnız homolog grubun üyeleri, grubun en küçük indeksli
    üyesinin fold'una taşınır. Homolog olmayan dizilerin fold'u düz KFold'dakiyle birebir aynı kalır."""
    from sklearn.model_selection import KFold
    n = len(seqs)
    fold = np.empty(n, int)
    for f, (_, te) in enumerate(KFold(n_splits, shuffle=True, random_state=seed).split(np.arange(n))):
        fold[te] = f
    hg, first = homology_groups(list(seqs)), {}
    for i in range(n):
        if hg[i] in first:
            fold[i] = fold[first[hg[i]]]
        else:
            first[hg[i]] = i
    return [(np.where(fold != f)[0], np.where(fold == f)[0]) for f in range(n_splits)]


def merged_groups(cohort, n_pairs=84):
    """Merge matched pairs sharing the same negative transcript (or locus) via Union-Find.
    cohort'ta 'seq' sütunu varsa, homolog dizileri (12-mer containment >= 0.5) içeren çiftler de
    birleştirilir (öldürme testi B1)."""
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

    if 'seq' in cohort.columns:
        hg = homology_groups(cohort['seq'].astype(str).tolist())
        seen_h = {}
        for i in range(len(cohort)):
            p = i % n_pairs
            if hg[i] in seen_h:
                union(p, seen_h[hg[i]])
            else:
                seen_h[hg[i]] = p

    roots = [find(i % n_pairs) for i in range(len(cohort))]
    unique_roots = {r: idx for idx, r in enumerate(sorted(set(roots)))}
    return np.array([unique_roots[r] for r in roots])
