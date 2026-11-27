"""
_common.py — Öldürme testleri (docs/kill_test_protocol.md) için ortak yardımcılar.

- Repo kökünü sys.path'e ekler ve çalışma dizinini köke alır (betikler `python kill_tests/x.py` ile çalışır).
- Negatif havuzu (run_matching_stability.build_pool) bir kez kurar ve cache/kt_pool.pkl'ye yazar.
  Havuz girdileri (Araport11, Set A, EVLncRNAs) değişirse cache/ klasörünü silin.
- Tohumlar protokoldeki/yayımlanmış betiklerdekiyle aynı: topluluk 5000+100e+i, stabilite 1000+i.
- record(): sonucu results/kill_tests/summary.csv'ye ekler (test, sonuç, detay, commit, zaman).
"""
import datetime
import os
import pickle
import subprocess
import sys
import warnings
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)
if not os.environ.get("SHOW_WARNINGS"):
    warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import rematch_set_B_clean as RM  # noqa: E402
import run_cross_benchmark_rf_svm as R  # noqa: E402
import run_matching_stability as ST  # noqa: E402
from utils import load_fasta  # noqa: E402

CACHE = os.path.join(ROOT, "cache")
RES = os.path.join(ROOT, "results", "kill_tests")
os.makedirs(CACHE, exist_ok=True)
os.makedirs(RES, exist_ok=True)

ENS_SEEDS = {e: [5000 + 100 * e + i for i in range(10)] for e in range(3)}
STAB_SEEDS = [1000 + i for i in range(10)]
LEAK_T = 0.5


def load_cohort():
    cohort = pd.read_csv(RM.COHORT_CSV)
    cseq = {k: v.upper().replace("U", "T") for k, v in load_fasta(RM.COHORT_FA).items()}
    cohort["seq"] = cohort.id.map(cseq)
    assert cohort.seq.notna().all(), "kohort FASTA'sında eksik id var"
    pos = cohort[cohort.label == 1].reset_index(drop=True)
    return cohort, pos


def load_pool(cohort):
    f = os.path.join(CACHE, "kt_pool.pkl")
    if os.path.exists(f):
        pool, known = pickle.load(open(f, "rb"))
        print(f"[cache] havuz {f} dosyasından okundu ({len(pool)} lokus)", flush=True)
    else:
        pool = ST.build_pool(cohort)
        known = list(pool.attrs["known_pos"])
        pickle.dump((pool, known), open(f, "wb"))
    pool.attrs["known_pos"] = known
    return pool


def ensemble_draws(pos, pool, e):
    return [ST.draw(pos, pool, seed=s)[0] for s in ENS_SEEDS[e]]


def load_queries(pool, species=("ath", "tomato", "pepper", "rice")):
    """Boru hattıyla aynı: >=200 nt, bilinen fonksiyonel (Set A poz + EVLncRNAs) ile örtüşenler çıkarılır."""
    out = {}
    known_pos = pd.Series(pool.attrs["known_pos"])
    for sp in species:
        q = pd.DataFrame(list(R.read_fasta(ST.QUERIES[sp]).items()), columns=["id", "seq"])
        q = q[q.seq.str.len() >= 200].reset_index(drop=True)
        known = R.leaked_mask(q.seq, known_pos)
        out[sp] = q[~known].reset_index(drop=True)
        print(f"Sorgu {sp}: {len(out[sp])} dizi (bilinen çıkarıldı: {int(known.sum())})", flush=True)
    return out


def shared_kmers(seqs, k=12):
    """Her dizi çifti için ortak k-mer sayısı (seyrek). Dönüş: (kmer kümeleri, [Counter j->ortak])."""
    ks = [{s[i:i + k] for i in range(len(s) - k + 1)} for s in seqs]
    idx = defaultdict(list)
    for i, kk in enumerate(ks):
        for m in kk:
            idx[m].append(i)
    shared = [Counter() for _ in seqs]
    for i, kk in enumerate(ks):
        c = shared[i]
        for m in kk:
            for j in idx[m]:
                if j != i:
                    c[j] += 1
    return ks, shared


def containment(c, ki, kj):
    """İki yönlü maksimum containment (protokolde katı tanım)."""
    return max(c / max(1, len(ki)), c / max(1, len(kj)))


def record(test, passed, detail):
    try:
        commit = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True,
                                         stderr=subprocess.DEVNULL).strip()
    except Exception:
        commit = "?"
    row = pd.DataFrame([{"test": test, "sonuc": "GEÇTİ" if passed else "KALDI", "detay": detail,
                         "commit": commit, "zaman": datetime.datetime.now().isoformat(timespec="seconds")}])
    f = os.path.join(RES, "summary.csv")
    row.to_csv(f, mode="a", header=not os.path.exists(f), index=False)
    print(f"\n### {test}: {'GEÇTİ' if passed else 'KALDI'} — {detail}", flush=True)
