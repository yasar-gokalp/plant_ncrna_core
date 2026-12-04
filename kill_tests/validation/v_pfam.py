"""
v_pfam.py — Kohort dizilerinde (anlamlı zincirin 3 çerçevesi, >=30 aa ORF parçaları) Pfam-A alan taraması (pyhmmer, Pfam'ın
kendi "gathering" eşikleri). Çıktı v_consensus.py'nin PFAM_TBL girdisidir.

Kurulum (bir kez):  pip install pyhmmer biopython
                    wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz   (~300 MB)
Çalıştırma:         python kill_tests/validation/v_pfam.py Pfam-A.hmm.gz [--both-strands]
                    (varsayılan yalnız anlamlı zincir; --both-strands yalnız karşılaştırma için)
Sonra:              PFAM_TBL=results/validation/pfam_hits.tsv CPC2_HOME=... PLANTLNCBOOST=... \
                    python kill_tests/validation/v_consensus.py
Çıktı: results/validation/pfam_hits.tsv  (id, pfam_acc, pfam_name, evalue)
"""
import gzip
import os
import sys

import pyhmmer
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
FA = os.path.join(ROOT, "data", "raw", "cohort_84_pairs.fa")
OUT = os.path.join(ROOT, "results", "validation", "pfam_hits.tsv")
MIN_AA = 30


def read_fasta(p):
    seqs, name = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).upper().replace("U", "T") for k, v in seqs.items()}


def peptides(nt, both=False):
    # Transkriptler yönlü: varsayılan yalnız anlamlı zincir (3 çerçeve). Ters zincir, antisens lncRNA'larda
    # karşıdaki protein geninin alanlarını bulur ve lncRNA'yı yanlışlıkla "kodlayan" gösterir.
    strands = (("+", Seq(nt)), ("-", Seq(nt).reverse_complement())) if both else (("+", Seq(nt)),)
    for strand, s in strands:
        for f in range(3):
            sub = s[f:]
            sub = sub[: len(sub) // 3 * 3]
            for k, pep in enumerate(str(sub.translate()).split("*")):
                if len(pep) >= MIN_AA:
                    yield f"{strand}{f}_{k}", pep.replace("X", "")


def _s(x):
    """pyhmmer sürümüne göre bytes ya da str gelir."""
    return x.decode() if isinstance(x, (bytes, bytearray)) else (x or "")


def main(hmm_path, both=False):
    alpha = pyhmmer.easel.Alphabet.amino()
    seqs = []
    for sid, nt in read_fasta(FA).items():
        for tag, pep in peptides(nt, both):
            seqs.append(pyhmmer.easel.TextSequence(name=f"{sid}|{tag}".encode(), sequence=pep).digitize(alpha))
    block = pyhmmer.easel.DigitalSequenceBlock(alpha, seqs)
    print(f"{len(seqs)} peptit parçası (>= {MIN_AA} aa)", flush=True)
    opener = gzip.open if hmm_path.endswith(".gz") else open
    rows = []
    with opener(hmm_path, "rb") as fh, pyhmmer.plan7.HMMFile(fh) as hf:
        for hits in pyhmmer.hmmsearch(hf, block, bit_cutoffs="gathering"):
            for h in hits.included:
                sid, tag = _s(h.name).split("|")
                rows.append((sid, tag[0], _s(hits.query.accession), _s(hits.query.name), f"{h.evalue:.2e}"))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("id\tstrand\tpfam_acc\tpfam_name\tevalue\n")
        for r in sorted(set(rows)):
            fh.write("\t".join(r) + "\n")
    print(f"{len({r[0] for r in rows})} dizide Pfam alanı -> {OUT}")


if __name__ == "__main__":
    main(sys.argv[1], both="--both-strands" in sys.argv)
