import os
from collections import Counter, defaultdict

import numpy as np

# Harici (repoda izlenmeyen) veriler için merkezi yollar. Ortam değişkeniyle değiştirilebilir.
EXTERNAL_DIR = os.environ.get("PNC_EXTERNAL", "data/external")
SET_A_DIR = os.environ.get("SET_A_DIR", os.path.join(EXTERNAL_DIR, "evlncrna_net_plant"))
REFSEQ_DIR = os.environ.get("REFSEQ_DIR", os.path.join(EXTERNAL_DIR, "refseq"))


def n_jobs(default=1):
    """Paralel iş sayısı: PNC_N_JOBS, yoksa SLURM_CPUS_PER_TASK, yoksa `default`.
    Sonuçlar iş sayısından bağımsızdır: her çekiliş/topluluk kendi tohumunu taşır."""
    for var in ("PNC_N_JOBS", "SLURM_CPUS_PER_TASK"):
        v = os.environ.get(var)
        if v and v.isdigit() and int(v) > 0:
            return int(v)
    return default


def require_network(step):
    """Ağ isteyen veri hazırlık adımları için. TRUBA'da hesaplama düğümlerinde internet yoktur:
    PNC_OFFLINE=1 iken bu adımlar net bir hatayla durur (girişte/login düğümünde çalıştırılmalı)."""
    if os.environ.get("PNC_OFFLINE") == "1":
        raise SystemExit(f"[çevrimdışı] '{step}' ağ erişimi istiyor. Bu adımı login düğümünde (PNC_OFFLINE "
                         f"olmadan) çalıştırın; çıktıları hesaplama işleri hazır veriden okur. Bkz. TRUBA.md")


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


_NT_CODE = np.full(256, -1, dtype=np.int64)
for _c, _v in zip(b"ACGT", range(4)):
    _NT_CODE[_c] = _v


def _kmer_codes(s, k):
    """Dizideki farklı k-mer'leri döndürür: ACGT'den oluşanlar 2 bitlik tamsayı kodu (np.int64), içinde başka
    harf (N, IUPAC) geçenler ayrı bir dize kümesi olarak. Referans uygulamadaki k-mer kümesiyle birebir aynıdır."""
    if len(s) < k:
        return np.empty(0, np.int64), set()
    a = _NT_CODE[np.frombuffer(s.encode("ascii", "replace"), dtype=np.uint8)]
    bad = a < 0
    a = np.where(bad, 0, a)
    w = np.lib.stride_tricks.sliding_window_view(a, k)
    codes = (w << (2 * np.arange(k - 1, -1, -1, dtype=np.int64))).sum(axis=1)
    if bad.any():
        badwin = np.lib.stride_tricks.sliding_window_view(bad, k).any(axis=1)
        other = {s[i:i + k] for i in np.where(badwin)[0]}
        codes = codes[~badwin]
    else:
        other = set()
    return np.unique(codes), other


def homology_groups(seqs, k=12, t=0.5, block=None):
    """Dizileri, iki yönlü 12-mer containment >= t olanları birleştirerek gruplar
    (paylaşılan farklı k-mer / iki dizinin küçük k-mer kümesi >= t; bağlı bileşenler).
    Öldürme testi B1: farklı lokuslardaki homolog diziler CV'de ayrı fold'lara düşmemeli.

    Ölçeklenebilir uygulama: k-mer'ler 2 bitlik kodlarla seyrek bir dizi x k-mer matrisine yazılır, paylaşılan
    k-mer sayıları satır blokları halinde seyrek matris çarpımıyla bulunur. Sonuç (gruplar ve etiket sırası)
    _homology_groups_reference ile birebir aynıdır; tests/test_homology.py bunu sınar."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    n = len(seqs)
    if n == 0:
        return np.empty(0, int)
    codes, others = zip(*(_kmer_codes(str(s).upper(), k) for s in seqs))
    extra = {}
    for o in others:
        for m in o:
            extra.setdefault(m, len(extra))
    base = 4 ** k
    cols = [np.concatenate([c, np.fromiter((base + extra[m] for m in o), np.int64, len(o))]) if o else c
            for c, o in zip(codes, others)]
    size = np.array([len(c) for c in cols])
    indptr = np.concatenate([[0], np.cumsum(size)])
    M = csr_matrix((np.ones(indptr[-1], np.int32), np.concatenate(cols) if n else [], indptr),
                   shape=(n, base + len(extra)))
    MT = M.T.tocsr()
    denom = np.maximum(size, 1)
    if block is None:
        block = int(os.environ.get("PNC_HOMOLOGY_BLOCK", 1000))
    rows, colz = [], []
    for b0 in range(0, n, block):
        S = (M[b0:b0 + block] @ MT).tocoo()      # paylaşılan k-mer sayıları
        i = S.row + b0
        j = S.col
        keep = j > i
        i, j, sh = i[keep], j[keep], S.data[keep]
        ok = np.maximum(sh / denom[i], sh / denom[j]) >= t
        rows.append(i[ok])
        colz.append(j[ok])
    r = np.concatenate(rows) if rows else np.empty(0, int)
    c = np.concatenate(colz) if colz else np.empty(0, int)
    G = csr_matrix((np.ones(len(r), np.int8), (r, c)), shape=(n, n))
    _, comp = connected_components(G, directed=False)
    lab = {}
    return np.array([lab.setdefault(x, len(lab)) for x in comp])


def _homology_groups_reference(seqs, k=12, t=0.5):
    """Özgün (yavaş, O(n^2)'ye yakın) uygulama; yalnız doğrulama testleri için tutulur."""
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
