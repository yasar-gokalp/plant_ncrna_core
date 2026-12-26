"""
annotation_context.py — Araport11 GFF3'ten transkript düzeyinde genomik bağlam ve biyotip.
Öldürme testi C1/C1b'nin bulgusu (negatifler anotasyon sınıfında eşleşmemişti) üzerine v2 eşleştirmesi için.

bağlam (öncelik sırasıyla; kendi geni hariç):
  örtüşen   : aynı iplikte bir protein kodlayan genin ekzonuyla örtüşür
  antisense : karşı iplikte bir protein kodlayan genle (gen aralığı) örtüşür
  intronik  : aynı iplikte bir protein kodlayan genin aralığında, ekzonlarıyla örtüşmeden
  intergenik: hiçbiri
katman (v2): <bağlam grubu>|<biyotip>; bağlam grubu: intergenik | antisense | genik (= örtüşen + intronik)
"""
import os
import pickle
import re
from collections import defaultdict

import numpy as np
import pandas as pd

from utils import clean_id

GFF_PATH = "data/raw/Araport11.gff3"
# Onbellek yeri kill_tests/_common.py ile AYNI kurala uyar: PNC_CACHE_DIR ayarliysa oraya
# (slurm/env.sh bunu $PNC_SCRATCH altina koyar), yoksa repo icindeki cache/ klasorune.
CACHE_F = os.path.join(os.environ.get("PNC_CACHE_DIR") or "cache", "annot.pkl")
CTX_GROUP = {"intergenik": "intergenik", "antisense": "antisense", "örtüşen": "genik", "intronik": "genik"}


def load_annotation(gff=GFF_PATH, cache=CACHE_F):
    if cache and os.path.exists(cache):
        return pickle.load(open(cache, "rb"))
    genes, tx, exons = {}, {}, defaultdict(list)
    skip = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR", "chromosome"}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            chrom, ft, s, e, strand, attr = p[0], p[2], int(p[3]), int(p[4]), p[6], p[8]
            mid, mpar, mbio = (re.search(rf"{k}=([^;]+)", attr) for k in ("ID", "Parent", "biotype"))
            bio = mbio.group(1) if mbio else ft
            if ft in ("gene", "ncRNA_gene"):
                if mid:
                    genes[clean_id(mid.group(1))] = (chrom, s, e, strand, bio)
            elif ft == "exon":
                if mpar:
                    for q in mpar.group(1).split(","):
                        exons[clean_id(q)].append((s, e))
            elif ft not in skip and mid:
                g = clean_id(mpar.group(1).split(",")[0]) if mpar else None
                tx[clean_id(mid.group(1))] = (chrom, s, e, strand, g, bio)
    pc_ex = defaultdict(list)
    for t, (c, s, e, st, g, b) in tx.items():
        if g in genes and genes[g][4] == "protein_coding":
            pc_ex[g] += exons.get(t, [])
    ann = {"genes": genes, "tx": tx, "exons": dict(exons), "pc_exons": dict(pc_ex)}
    if cache:
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        pickle.dump(ann, open(cache, "wb"))
    return ann


def genomic_context(ids, ann):
    G = ann["genes"]
    pcs = {}
    for g, (c, s, e, st, b) in G.items():
        if b == "protein_coding":
            pcs.setdefault(c, []).append((s, e, st, g))
    arr = {c: (np.array([x[0] for x in v]), np.array([x[1] for x in v]), np.array([x[2] for x in v]),
               np.array([x[3] for x in v])) for c, v in pcs.items()}
    out = []
    for t in ids:
        if t not in ann["tx"]:
            out.append({"id": t, "bağlam": "bilinmiyor", "uzaklık": np.nan, "biyotip": "?", "kromozom": "?",
                        "iplik": "?"})
            continue
        c, s, e, st, g, b = ann["tx"][t]
        texs = ann["exons"].get(t, [(s, e)])
        ctx, dist = "intergenik", np.nan
        if c in arr:
            S, E, ST_, GN = arr[c]
            other = GN != g
            ov = other & (S <= e) & (E >= s)
            gap = np.where(ov, 0, np.minimum(np.abs(S - e), np.abs(s - E)))
            dist = float(gap[other].min()) if other.any() else np.nan
            for j in np.where(ov)[0]:
                if ST_[j] == st:
                    gex = ann["pc_exons"].get(GN[j], [])
                    if any(a <= y2 and bb >= x2 for (x2, y2) in texs for (a, bb) in gex):
                        ctx = "örtüşen"
                        break
            if ctx != "örtüşen":
                if (ov & (ST_ != st)).any():
                    ctx = "antisense"
                elif (ov & (ST_ == st)).any():
                    ctx = "intronik"
        gb = G.get(g, (None, None, None, None, "?"))[4]
        out.append({"id": t, "bağlam": ctx, "uzaklık": dist, "biyotip": gb, "kromozom": c, "iplik": st})
    return pd.DataFrame(out)


def add_strata(df, ann):
    """df'e bağlam, biyotip ve v2 katmanı ('stratum') sütunlarını ekler."""
    ctx = genomic_context(df.id, ann).set_index("id")
    attrs = dict(df.attrs)
    df = df.copy()
    df.attrs = attrs
    df["bağlam"] = df.id.map(ctx.bağlam)
    df["biyotip"] = df.id.map(ctx.biyotip)
    df["stratum"] = df.bağlam.map(CTX_GROUP).fillna("bilinmiyor") + "|" + df.biyotip.astype(str)
    return df
