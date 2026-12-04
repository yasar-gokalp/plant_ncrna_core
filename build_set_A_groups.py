"""
build_set_A_groups.py - Generate gene-level grouping table for Set A (EVlncRNA-net plant dataset).

Outputs:
    data/raw/set_A_groups.csv
    Columns: id, label, species, group
"""

import json
import os
import re
import time
import urllib.request
from collections import Counter

import pandas as pd

from utils import SET_A_DIR as EVLNCRNA_DIR
from utils import require_network
OUT_CSV = "data/raw/set_A_groups.csv"
K = 12
KMER_OVERLAP_THRESHOLD = 0.5


def load_evlncrna_split(fa_path, label_path):
    with open(fa_path) as f:
        lines = [line.strip() for line in f if line.strip()]
    with open(label_path) as f:
        labels = [int(x) for x in f.read().split()]
    recs = [(lines[i][1:].split()[0], lines[i + 1].upper()) for i in range(0, len(lines), 2)]
    assert len(recs) == len(labels), f"Mismatch between FASTA ({len(recs)}) and labels ({len(labels)})"
    return recs, labels


def extract_acc(header):
    parts = [x for x in header.split("|") if x]
    return parts[3] if len(parts) >= 4 else parts[0].split()[0]


def kmers_set(seq, k=K):
    if len(seq) < k:
        return set()
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def fetch_ncbi_gene_and_species(accs, batch_size=40):
    """Fetch GeneID/locus/gene and organism from NCBI GenBank (same logic as full_locus_check.py)."""
    require_network("fetch_ncbi_gene_and_species (NCBI/Ensembl REST)")
    gene_map = {}
    species_map = {}
    unique_accs = list(dict.fromkeys(accs))

    for i in range(0, len(unique_accs), batch_size):
        batch = unique_accs[i:i + batch_size]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            "?db=nuccore&id=" + ",".join(batch) + "&rettype=gb&retmode=text"
        )
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            text = resp.read().decode("utf-8", errors="replace")

        for rec in text.split("\n//\n"):
            ver = re.search(r"VERSION\s+(\S+)", rec)
            if not ver:
                continue
            acc = ver.group(1)

            org = re.search(r"^\s+ORGANISM\s+(.+)$", rec, flags=re.MULTILINE)
            if org:
                words = org.group(1).strip().split()
                species_map[acc] = " ".join(words[:2]) if len(words) >= 2 else words[0]

            gid = re.search(r"GeneID:(\d+)", rec)
            locus = re.search(r'/locus_tag="([^"]+)"', rec)
            gene = re.search(r'/gene="([^"]+)"', rec)
            id_val = (
                f"GeneID:{gid.group(1)}"
                if gid
                else (
                    f"Locus:{locus.group(1)}"
                    if locus
                    else (f"Gene:{gene.group(1)}" if gene else None)
                )
            )
            if id_val:
                gene_map[acc] = id_val

        if i + batch_size < len(unique_accs):
            time.sleep(0.35)

    return gene_map, species_map


def infer_neg_gene_and_species(tid, ens_species_cache):
    """Strip Ensembl transcript isoform suffix to gene level and infer species."""
    if tid.startswith("AT"):
        return re.sub(r"\.\d+$", "", tid), "Arabidopsis thaliana"
    if tid.startswith("Zm"):
        return re.sub(r"_T\d+$", "", tid), "Zea mays"
    if tid.startswith("TraesCS"):
        return re.sub(r"\.\d+$", "", tid), "Triticum aestivum"
    if tid.startswith("Os"):
        return re.sub(r"-\d+$", "", tid), "Oryza sativa"
    if tid.startswith("ENSRNA"):
        gene_id = re.sub(r"-T\d+$", "", tid)
        species = ens_species_cache.get(gene_id, "Unknown")
        return gene_id, species
    return re.sub(r"(\.\d+|_T\d+|-T\d+)$", "", tid), "Unknown"


def fetch_ensembl_plants_species(gene_ids):
    """Best-effort lookup of species for ENSRNA* IDs via Ensembl Plants REST API."""
    require_network("fetch_ensembl_plants_species (NCBI/Ensembl REST)")
    species_map = {}
    for gid in sorted(set(gene_ids)):
        url = f"https://rest.ensembl.org/lookup/id/{gid}?content-type=application/json"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        try:
            with urllib.request.urlopen(req, timeout=15) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                sp = data.get("species", "")
                if sp:
                    parts = sp.split("_")
                    species_map[gid] = f"{parts[0].capitalize()} {' '.join(parts[1:])}".strip()
        except Exception:
            species_map[gid] = "Unknown"
    return species_map


def main():
    tr_recs, tr_labels = load_evlncrna_split(
        os.path.join(EVLNCRNA_DIR, "plant_train.fa"),
        os.path.join(EVLNCRNA_DIR, "plant_train_label"),
    )
    te_recs, te_labels = load_evlncrna_split(
        os.path.join(EVLNCRNA_DIR, "plant_test.fa"),
        os.path.join(EVLNCRNA_DIR, "plant_test_label"),
    )

    all_recs = [(extract_acc(h), s, l) for (h, s), l in zip(tr_recs, tr_labels)] + [
        (extract_acc(h), s, l) for (h, s), l in zip(te_recs, te_labels)
    ]

    pos_indices = [i for i, (_, _, l) in enumerate(all_recs) if l == 1]
    neg_indices = [i for i, (_, _, l) in enumerate(all_recs) if l == 0]
    pos_accs = [all_recs[i][0] for i in pos_indices]

    print(f"[1/4] Loaded Set A: {len(all_recs)} total ({len(pos_indices)} pos, {len(neg_indices)} neg)")
    print("[2/4] Querying NCBI GenBank for positive GeneID and species...")
    gene_map, pos_species_map = fetch_ncbi_gene_and_species(pos_accs)

    # Union-Find over positives (indexed 0..len(pos_indices)-1)
    n_pos = len(pos_indices)
    parent = list(range(n_pos))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # Step A: Merge positives sharing the same NCBI GeneID / Locus / Gene
    seen_gene = {}
    no_gene_pos = []
    for p_idx, rec_idx in enumerate(pos_indices):
        acc = all_recs[rec_idx][0]
        g = gene_map.get(acc)
        if g is not None:
            if g in seen_gene:
                union(p_idx, seen_gene[g])
            else:
                seen_gene[g] = p_idx
        else:
            no_gene_pos.append(p_idx)

    print(f"      NCBI GeneID/locus mapped: {n_pos - len(no_gene_pos)}/{n_pos}; unmapped: {len(no_gene_pos)}")

    # Step B: For unmapped positives, compute 12-mer overlap (>= 0.5) against all positives and union
    print(f"[3/4] Running {K}-mer overlap (>= {KMER_OVERLAP_THRESHOLD}) Union-Find for {len(no_gene_pos)} unmapped positives...")
    pos_kmers = [kmers_set(all_recs[rec_idx][1], K) for rec_idx in pos_indices]

    unmapped_merged_any = set()
    unmapped_merged_with_mapped = set()
    unmapped_merged_with_unmapped = set()
    no_gene_set = set(no_gene_pos)

    for i in no_gene_pos:
        ki = pos_kmers[i]
        if not ki:
            continue
        for j in range(n_pos):
            if i == j:
                continue
            kj = pos_kmers[j]
            if not kj:
                continue
            # Containment overlap (symmetric: max(cont(i->j), cont(j->i)))
            overlap = len(ki & kj) / max(1, min(len(ki), len(kj)))
            if overlap >= KMER_OVERLAP_THRESHOLD:
                union(i, j)
                unmapped_merged_any.add(i)
                if j in no_gene_set:
                    unmapped_merged_with_unmapped.add(i)
                    unmapped_merged_with_unmapped.add(j)
                else:
                    unmapped_merged_with_mapped.add(i)

    # Assign canonical group names for each positive Union-Find component
    comp_members = {}
    for p_idx in range(n_pos):
        r = find(p_idx)
        comp_members.setdefault(r, []).append(p_idx)

    pos_group_name = {}
    kmer_cluster_id = 0
    for r, members in sorted(comp_members.items()):
        mapped_genes = sorted({gene_map[all_recs[pos_indices[m]][0]] for m in members if all_recs[pos_indices[m]][0] in gene_map})
        if mapped_genes:
            gname = mapped_genes[0]
        elif len(members) > 1:
            kmer_cluster_id += 1
            gname = f"KMER12_CLUSTER_{kmer_cluster_id:02d}"
        else:
            gname = f"UNMAPPED:{all_recs[pos_indices[members[0]]][0]}"
        for m in members:
            pos_group_name[m] = gname

    # Step C: Process negatives
    ensrna_genes = [
        re.sub(r"-T\d+$", "", all_recs[i][0])
        for i in neg_indices
        if all_recs[i][0].startswith("ENSRNA")
    ]
    ens_species_cache = fetch_ensembl_plants_species(ensrna_genes) if ensrna_genes else {}

    rows = []
    pos_pos_lookup = {rec_idx: p_idx for p_idx, rec_idx in enumerate(pos_indices)}
    for rec_idx, (tid, _, label) in enumerate(all_recs):
        if label == 1:
            p_idx = pos_pos_lookup[rec_idx]
            species = pos_species_map.get(tid, "Unknown")
            group = pos_group_name[p_idx]
        else:
            group, species = infer_neg_gene_and_species(tid, ens_species_cache)
        rows.append({"id": tid, "label": label, "species": species, "group": group})

    df = pd.DataFrame(rows, columns=["id", "label", "species", "group"])
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)
    df.to_csv(OUT_CSV, index=False)

    print(f"[4/4] Saved: {OUT_CSV}")
    print("\n" + "=" * 72)
    print("SET A GROUPING SUMMARY")
    print("=" * 72)
    print(f"Total rows             : {len(df)}")
    print(f"Positives (label=1)    : {(df['label'] == 1).sum()}")
    print(f"Negatives (label=0)    : {(df['label'] == 0).sum()}")
    print(f"Unique groups (total)  : {df['group'].nunique()}")
    print(f"  Positive groups      : {df.loc[df['label'] == 1, 'group'].nunique()}")
    print(f"  Negative groups      : {df.loc[df['label'] == 0, 'group'].nunique()}")
    cross_overlap = set(df.loc[df['label'] == 1, 'group']) & set(df.loc[df['label'] == 0, 'group'])
    print(f"  Cross-class overlap  : {len(cross_overlap)}")
    print(f"\nUnmapped positives (no GeneID): {len(no_gene_pos)}")
    print(f"  Merged via 12-mer (>= {KMER_OVERLAP_THRESHOLD}) : {len(unmapped_merged_any)} / {len(no_gene_pos)}")
    print(f"    - Merged into mapped GeneID group : {len(unmapped_merged_with_mapped)}")
    print(f"    - Merged with other unmapped pos  : {len(unmapped_merged_with_unmapped)}")
    print(f"  Remaining singleton unmapped        : {len(no_gene_pos) - len(unmapped_merged_any)}")
    print("\nSpecies distribution:")
    for sp, cnt in Counter(df["species"]).most_common():
        print(f"  {sp:<28}: {cnt}")
    print("=" * 72)


if __name__ == "__main__":
    main()
