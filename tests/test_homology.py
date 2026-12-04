"""Hızlı homology_groups'un özgün (referans) uygulamayla birebir aynı grupları verdiğini sınar.
Çalıştırma: python -m pytest tests/ -q   (ya da: python tests/test_homology.py)"""
import os
import random
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from utils import _homology_groups_reference, homology_groups  # noqa: E402


def _rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _cases():
    rng = random.Random(7)
    base = [_rand_seq(rng, rng.randint(150, 900)) for _ in range(120)]
    fam = []
    for s in base[:30]:                       # homolog aileler: alt dizi, nokta mutasyonu, birleşik
        fam.append(s[50:])
        m = list(s)
        for p in rng.sample(range(len(m)), 5):
            m[p] = rng.choice("ACGT")
        fam.append("".join(m))
    edge = ["", "ACG", "N" * 30, "ACGTN" * 60, ("ACGTN" * 60) + "A",
            base[0][:200].replace("A", "N", 4), base[1].lower(), base[2][:12], base[2][:11]]
    return {"rastgele": base, "aileler": base + fam, "kenar": base[:20] + edge}


def test_matches_reference():
    for name, seqs in _cases().items():
        for t in (0.3, 0.5, 0.8):
            a = homology_groups(seqs, t=t)
            b = _homology_groups_reference([s.upper() for s in seqs], t=t)
            assert np.array_equal(a, b), f"{name}, t={t}: gruplar farklı"


def test_block_size_irrelevant():
    seqs = _cases()["aileler"]
    assert np.array_equal(homology_groups(seqs, block=7), homology_groups(seqs, block=10_000))


def test_cohort_if_present():
    import pandas as pd
    fa = os.path.join(ROOT, "data", "raw", "cohort_84_pairs.fa")
    csv = os.path.join(ROOT, "data", "raw", "strictly_matched_cohort.csv")
    if not (os.path.exists(fa) and os.path.exists(csv)):
        return
    from utils import load_fasta
    seqs = load_fasta(fa)
    cs = [seqs[i] for i in pd.read_csv(csv).id]
    assert np.array_equal(homology_groups(cs), _homology_groups_reference(cs))


if __name__ == "__main__":
    test_matches_reference()
    test_block_size_irrelevant()
    test_cohort_if_present()
    print("tamam: hızlı homology_groups referansla birebir aynı")
