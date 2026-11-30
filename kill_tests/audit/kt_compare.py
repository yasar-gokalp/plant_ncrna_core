"""Temiz klonda yeniden koşulan kill testlerinin summary.csv satırlarını referansla karşılaştırır.
Referans: masaüstü summary.csv'de aynı test adının SON satırı. Karşılaştırılan: sonuç + detay metni (birebir).
Kullanım: python kt_compare.py <klon_kökü> <referans_summary.csv> [<diğer_klon_kökü>]"""
import sys

import pandas as pd


def new_rows(root):
    s = pd.read_csv(f"{root}/results/kill_tests/summary.csv")
    n0 = int(open(f"{root}/a2_out/summary_baseline_lines").read().strip()) - 1   # başlık hariç
    return s.iloc[n0:].reset_index(drop=True)


root, ref_f = sys.argv[1], sys.argv[2]
ref = pd.read_csv(ref_f)
new = new_rows(root)
n_same = n_diff = n_noref = 0
for r in new.itertuples():
    m = ref[ref.test == r.test]
    if m.empty:
        print(f"[REFERANS YOK] {r.test}: {r.sonuc} — {r.detay}")
        n_noref += 1
        continue
    o = m.iloc[-1]
    if (o.sonuc, str(o.detay)) == (r.sonuc, str(r.detay)):
        n_same += 1
        print(f"[AYNI]  {r.test}: {r.sonuc}")
    else:
        n_diff += 1
        print(f"[FARK]  {r.test}\n   ref ({o.commit}): {o.sonuc} — {o.detay}\n   yeni         : {r.sonuc} — {r.detay}")
print(f"\nÖzet: {len(new)} yeni satır | aynı {n_same} | farklı {n_diff} | referanssız {n_noref}")

if len(sys.argv) > 3:
    other = new_rows(sys.argv[3])
    a = new[["test", "sonuc", "detay"]].astype(str).reset_index(drop=True)
    b = other[["test", "sonuc", "detay"]].astype(str).reset_index(drop=True)
    same = a.shape == b.shape and (a.values == b.values).all()
    print(f"Hash tohumları arası (bu klon vs {sys.argv[3]}): {'AYNI' if same else 'FARKLI'}")
    if not same and a.shape == b.shape:
        for i in range(len(a)):
            if not (a.iloc[i].values == b.iloc[i].values).all():
                print(f"   {a.test[i]}:\n     {a.detay[i]}\n     {b.detay[i]}")
