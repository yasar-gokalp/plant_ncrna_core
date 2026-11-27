"""
crop_test_n2a.py — Uzunluk mekanizmasının nedensel testi (N2a koşulu).

Soru: EVlncRNA-net'in N2a'daki yüksek skoru (0.86-0.88) uzunluk bilgisinden mi geliyor?
Yöntem: Yeniden eğitim YOK. Her fold için kaydedilmiş N2a checkpoint'i (fold_k.ckpt) yüklenir,
o fold'un TEST dizileri sabit uzunlukta (ortadan) kırpılarak yeniden skorlanır.
Kırpılınca tüm diziler aynı uzunlukta olur: hem dolgulu one-hot girdideki, hem k-mer graf
sayımlarındaki uzunluk bilgisi ortadan kalkar.

Koşullar:
  full     : kırpma yok (sağlamlık kontrolü; OOF CSV'deki AUROC'a yakın çıkmalı)
  crop200  : tüm test dizileri ortadan 200 nt (200'den kısa dizi -> analiz dışı)
  crop300  : 300 nt (N2a negatiflerinin önemli kısmı <300 -> seçilim değişir, ikincil)
Karşılaştırma: aynı fold'larda tam uzunlukta eğitilmiş len+GC RF, Dinük RF, 3-mer SVM; testte aynı kırpma.

Yorum:
  EVlncRNA-net AUROC crop200'de N1 seviyesine (~0.72) veya altına inerse -> skor büyük ölçüde uzunluk kaynaklı.
  k-mer modelleri daha az düşerse -> kısayol özellikle dolgulu girdi/graf sayımıyla ilgili.

UYARI: retrain_negative_definition_evlncrnanet.py'yi N2a için TEKRAR ÇALIŞTIRMA; mevcut checkpoint'i
"resume" edip ardından SİLİYOR (os.remove). Bu betik checkpoint'lere sadece okuma yapar.

Çalıştırma (EVLncRNA-net klasöründen, venv ile):
  python crop_test_n2a.py   [CKPT_DIR=/data/evlncrnanet_ckpt/neg_def/N2a]
"""
import os
import warnings

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score
from torch_geometric.loader import DataLoader

import retrain_negative_definition_evlncrnanet as RN  # CORE_DIR'i sys.path'e ekler
import run_cross_benchmark_rf_svm as R               # plant_ncrna_core: k-mer özellikleri/modeller
from model import FocalLoss, mynet
from sklearn.ensemble import RandomForestClassifier

warnings.filterwarnings("ignore")
CKPT_DIR = os.environ.get("CKPT_DIR", "/data/evlncrnanet_ckpt/neg_def/N2a")
CROPS = {"full": None, "crop200": 200, "crop300": 300}
rng = np.random.default_rng(42)


def center_crop(s, L):
    if L is None:
        return s
    start = (len(s) - L) // 2
    return s[start:start + L]


def lengc(seqs):
    return np.array([[len(s), (s.count("G") + s.count("C")) / max(len(s), 1)] for s in seqs])


def kfeat(seqs, which):
    df = pd.DataFrame({"seq": list(seqs)})
    if which == "len+GC":
        return lengc(df["seq"])
    return R.features(df)[which]


def boot(y, s, n=2000):
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    v = [roc_auc_score(y[i], s[i]) for i in
         (np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))]) for _ in range(n))]
    return np.percentile(v, [2.5, 97.5])


def main():
    torch.set_num_threads(RN.N_THREADS)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    oof = pd.read_csv(RN.OOF_CSV)
    d = oof[oof.condition == "N2a"].reset_index(drop=True)
    seqs = {k: v.replace("U", "T").upper() for k, v in RN.load_fasta(RN.SET_B_FASTA).items()}
    for split in ("train", "test"):
        for k, v in RN.read_set_a_fasta(os.path.join(RN.SET_A_DIR, f"plant_{split}.fa")).items():
            seqs.setdefault(k, v.replace("U", "T").upper())
    missing = [i for i in d.id if i not in seqs]
    assert not missing, f"{len(missing)} N2a id'si için dizi yok: {missing[:3]}"
    d["seq"] = d.id.map(seqs)
    y, folds = d.label.values, d.fold.values
    print(f"N2a: {y.sum()} poz / {(1 - y).sum()} neg | uzunluk medyan poz {np.median([len(s) for s in d.seq[y == 1]]):.0f}, "
          f"neg {np.median([len(s) for s in d.seq[y == 0]]):.0f}")

    scores = {m: {c: np.full(len(d), np.nan) for c in CROPS} for m in
              ["EVlncRNA-net", "len+GC RF", "Dinük RF", "3-mer SVM"]}
    crit = FocalLoss()
    for k in sorted(np.unique(folds)):
        te = np.where(folds == k)[0]
        tr = np.where(folds != k)[0]
        ckpt = os.path.join(CKPT_DIR, f"fold_{k}.ckpt")
        assert os.path.exists(ckpt), f"Checkpoint yok: {ckpt}"
        net = mynet(label_num=2, K=RN.K, d=RN.D, node_hidden_dim=3, other_feature_dim=128,
                    other_feature_dim_in=RN.MAX_LEN).to(device)
        net.load_state_dict(torch.load(ckpt, map_location=device))

        # k-mer modelleri: tam uzunlukta eğit (fold eğitim kısmı)
        tr_seqs = d.seq.values[tr]
        kmods = {
            "len+GC RF": (RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42)
                          .fit(kfeat(tr_seqs, "len+GC"), y[tr]), "len+GC"),
            "Dinük RF": (R.make_model("RF").fit(kfeat(tr_seqs, "Dinük(16)"), y[tr]), "Dinük(16)"),
            "3-mer SVM": (R.make_model("SVM").fit(kfeat(tr_seqs, "3-mer(64)"), y[tr]), "3-mer(64)"),
        }
        for cname, L in CROPS.items():
            idx = np.array([i for i in te if L is None or len(d.seq[i]) >= L])
            if len(idx) < 2:
                continue
            cs = [center_crop(d.seq[i], L) for i in idx]
            ds = RN.build_graphs(cs, y[idx], threads=RN.N_THREADS)
            loader = DataLoader(ds, batch_size=RN.safe_eval_bs(len(ds)), shuffle=False,
                                follow_batch=["x_src", "x_dst"])
            _, _, probs, _ = RN.evaluate_loader(loader, net, device, crit)
            scores["EVlncRNA-net"][cname][idx] = probs
            for mname, (m, feat) in kmods.items():
                scores[mname][cname][idx] = R.score(m, kfeat(cs, feat))
        print(f"fold {k} tamam", flush=True)

    ref = roc_auc_score(y, d.prob.values)
    print(f"\nSağlamlık: OOF CSV'deki EVlncRNA-net N2a AUROC = {ref:.3f} (full ile yakın olmalı)")
    rows = []
    for m, byc in scores.items():
        row = {"Model": m}
        for c, s in byc.items():
            ok = ~np.isnan(s)
            yy, ss = y[ok], s[ok]
            lo, hi = boot(yy, ss)
            row[c] = f"{roc_auc_score(yy, ss):.3f} [{lo:.2f}-{hi:.2f}] (n={yy.sum()}/{(1 - yy).sum()})"
        rows.append(row)
    res = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print("\n=== N2a KIRPMA TESTİ | AUROC [%95 GA] (n=poz/neg) ===")
    print(res.to_string(index=False))
    res.to_csv("crop_test_n2a_results.csv", index=False)
    print("\nKaydedildi: crop_test_n2a_results.csv")


if __name__ == "__main__":
    main()
