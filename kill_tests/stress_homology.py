"""
stress_homology.py — homology_groups'un girdi büyüklüğüyle nasıl ölçeklendiğini ölçer (süre ve tepe bellek).
TRUBA'ya göndermeden önce "N katı girdide ne kadar RAM ve süre gerekir" sorusunu cevaplar.

Tasarım notu: YALNIZ aşağı doğru alt örnekleme yapılır (gerçek dizilerin bir kısmı). Dizileri çoğaltarak
yapay olarak büyütmek homolog yapısını bozar (birebir kopyalar mükemmel homolog olur, seyrek matris
yoğunlaşır), ölçüm yanlı çıkar. Bu yüzden ölçüm gerçek veride yapılır, büyük N'ler log-log eğriden
KESTİRİLİR ve raporda kestirim olarak etiketlenir.

Her ölçüm ayrı bir alt süreçte koşar; böylece ru_maxrss (tepe bellek) her boyut için temiz okunur.

Kullanım:
  python stress_homology.py                 # tüm ölçümler + özet
  python stress_homology.py --frac 0.5      # tek ölçüm (alt süreç modu, JSON basar)
  python stress_homology.py --fracs 0.2,0.5,1.0 --block 1000
"""
import argparse
import json
import os
import platform
import resource
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, ROOT)


def peak_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1024 ** 3 if platform.system() == "Darwin" else r / 1024 ** 2


def load_seqs():
    import utils as U
    path = U.resolve_cohort_fasta()
    seqs = U.load_fasta(path)
    ids = sorted(seqs)                       # determinizm: id sırası sabit
    return path, ids, [seqs[i] for i in ids]


def measure(frac, block, seed=0):
    """Tek ölçüm: diziler alt örneklenir, homology_groups koşturulur, süre ve tepe bellek döner."""
    import utils as U
    path, ids, seq = load_seqs()
    n_all = len(seq)
    n = max(2, int(round(n_all * frac)))
    rng = np.random.default_rng(seed)
    pick = np.sort(rng.choice(n_all, n, replace=False))   # sıralı: girdi sırası deterministik
    sub = [seq[i] for i in pick]
    nt = sum(len(s) for s in sub)

    t0 = time.perf_counter()
    lab = U.homology_groups(sub, block=block)
    dt = time.perf_counter() - t0

    return {"frac": frac, "n": n, "n_all": n_all, "nt": nt, "block": block,
            "seconds": round(dt, 3), "peak_gb": round(peak_gb(), 3),
            "n_groups": int(lab.max()) + 1 if len(lab) else 0, "fasta": path}


def git_label():
    def g(*a):
        try:
            return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True,
                                  timeout=10).stdout.strip()
        except Exception:
            return "?"
    dirty = bool(g("status", "--porcelain"))
    return {"branch": g("rev-parse", "--abbrev-ref", "HEAD"),
            "commit": g("rev-parse", "--short", "HEAD"), "dirty": dirty}


def fit(x, y):
    """log-log doğru uydurur: y ~ c * x**p. (p, c) döner. 2'den az nokta varsa (nan, nan)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = (x > 0) & (y > 0)
    if ok.sum() < 2:
        return float("nan"), float("nan")
    p, b = np.polyfit(np.log(x[ok]), np.log(y[ok]), 1)
    return p, float(np.exp(b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--frac", type=float, help="alt süreç modu: tek ölçüm yapıp JSON bas")
    ap.add_argument("--fracs", default="0.2,0.35,0.5,0.7,1.0")
    ap.add_argument("--block", type=int, default=int(os.environ.get("PNC_HOMOLOGY_BLOCK", 1000)))
    ap.add_argument("--block-sweep", default="", help="1.0x'te ayrıca denenecek block değerleri, ör. 250,500")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "stress", "homology_scaling.csv"))
    a = ap.parse_args()

    if a.frac is not None:                     # ---- alt süreç modu ----
        print(json.dumps(measure(a.frac, a.block)))
        return

    git = git_label()
    print(f"dal: {git['branch']} @ {git['commit']}" + ("  [COMMIT'LENMEMİŞ DEĞİŞİKLİK VAR]" if git["dirty"] else ""))
    if git["dirty"]:
        print("  uyarı: ölçülen kod commit'li halinden farklı; TRUBA'daki kodla aynı olmayabilir")
    print(f"block = {a.block}  (PNC_HOMOLOGY_BLOCK ile değişir)\n")

    jobs = [(f, a.block) for f in sorted(float(x) for x in a.fracs.split(","))]
    jobs += [(1.0, int(b)) for b in a.block_sweep.split(",") if b.strip()]

    rows = []
    for frac, block in jobs:
        env = dict(os.environ, PNC_HOMOLOGY_BLOCK=str(block))
        cmd = [sys.executable, os.path.abspath(__file__), "--frac", str(frac), "--block", str(block)]
        t0 = time.perf_counter()
        p = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if p.returncode != 0:
            tail = (p.stderr or "").strip().splitlines()[-3:]
            print(f"  frac={frac} block={block}: ÇÖKTÜ ({p.returncode})")
            for t in tail:
                print("    " + t)
            rows.append({"frac": frac, "block": block, "n": None, "seconds": None, "peak_gb": None,
                         "status": f"crash:{p.returncode}"})
            continue
        r = json.loads(p.stdout.strip().splitlines()[-1])
        r["status"] = "ok"
        r["wall_total_s"] = round(time.perf_counter() - t0, 1)
        rows.append(r)
        print(f"  n={r['n']:>6}  block={block:>5}  {r['seconds']:>7.2f} sn  "
              f"{r['peak_gb']:>5.2f} GB  grup={r['n_groups']}")

    import pandas as pd
    T = pd.DataFrame(rows)
    for k, v in git.items():
        T[f"git_{k}"] = v
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    T.to_csv(a.out, index=False)

    base = T[(T.status == "ok") & (T.block == a.block)]
    if len(base) >= 2:
        pt, ct = fit(base.n, base.seconds)
        pm, cm = fit(base.n, base.peak_gb)
        n1 = int(base.n.max())
        print(f"\nÖlçek üsleri (n = dizi sayısı, {len(base)} nokta):")
        print(f"  süre   ~ n^{pt:.2f}")
        print(f"  bellek ~ n^{pm:.2f}")
        print(f"\nKESTİRİM (ölçülmedi, eğriden uzatıldı; n_şimdi = {n1}):")
        print(f"  {'kat':>5} {'n':>9} {'süre':>12} {'tepe bellek':>13}")
        for mult in (2, 5, 10, 20):
            n = n1 * mult
            s, g = ct * n ** pt, cm * n ** pm
            s_txt = f"{s:.0f} sn" if s < 120 else (f"{s/60:.0f} dk" if s < 7200 else f"{s/3600:.1f} sa")
            print(f"  {mult:>4}x {n:>9} {s_txt:>12} {g:>10.1f} GB")
        print("\nNot: bellek büyük ölçüde block ile ayarlanır. TRUBA'da OOM olursa")
        print("     PNC_HOMOLOGY_BLOCK düşürülür (ör. 250); süre bir miktar artar.")
    print(f"\nyazıldı: {a.out}")


if __name__ == "__main__":
    main()
