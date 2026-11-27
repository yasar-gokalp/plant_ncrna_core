"""
leakage_kmer.py - EVlncRNA-net bitki test seti icin duzeltilmis sizinti analizi.

Neden yeni betik?
  1) cd-hit-est-2d varsayilan -s2 1.0 ile sadece egitimdeki dizi testtekinden
     UZUN (ya da esit) ise kumeleme yapar. Testteki dizi daha uzunsa (or. XR_969892.1,
     3467 nt vs egitim 3333 nt) eslesme hic aranmaz -> "0/32" sonucu guvenilir degil.
  2) homology_check.py'deki "identity" = skor / uzun dizi boyu; skor bosluk
     cezalarini da icerdigi icin gercek benzerligin ALT siniridir ve ilk 1500 nt
     ile sinirlidir -> bazi sizintilar kaciyor (or. NR_139788.1, NR_143949.1).

Yontem: her test dizisinin 12-mer'lerinin, egitimdeki herhangi bir dizinin
12-mer kumesinde bulunma orani (containment). Hem pozitifler hem negatifler
icin hesaplanir. Repo kok dizininden calistirin:  python leakage_kmer.py
"""
import numpy as np
import torch
from scipy.stats import hypergeom
from sklearn.metrics import matthews_corrcoef, roc_auc_score
from torch_geometric.loader import DataLoader
from train import Biodata
from model import mynet

K = 12
THRESHOLDS = [0.3, 0.5, 0.7]
MAIN_T = 0.5
N_BOOT = 2000
rng = np.random.default_rng(42)


def load(fa, lab):
    lines = open(fa).read().splitlines()
    labels = [int(x) for x in open(lab).read().split()]
    recs = [(lines[i][1:].split()[0], lines[i + 1].upper()) for i in range(0, len(lines), 2)]
    assert len(recs) == len(labels), "FASTA ve etiket sayisi uyusmuyor"
    return recs, labels


def acc(h):
    p = h.split('|')
    return p[3] if len(p) >= 4 else h


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def boot_auc(y, p):
    y, p = np.asarray(y), np.asarray(p)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    vals = []
    for _ in range(N_BOOT):  # sinif-tabakali bootstrap
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals.append(roc_auc_score(y[idx], p[idx]))
    return np.percentile(vals, [2.5, 97.5])


# --- 1. Model tahminleri (run_eval.py ile ayni ayarlar) ---
model = mynet(label_num=2, K=3, d=3, node_hidden_dim=3, other_feature_dim=128, other_feature_dim_in=4000)
model.load_state_dict(torch.load('model/plant.ckpt', map_location='cpu'))
model.eval()
testset = Biodata(fasta_file='dataset/plant/plant_test.fa', feature_file='dataset/plant/test_fea.npz', K=3, d=3).encode(thread=4)
probs, preds = [], []
with torch.no_grad():
    for b in DataLoader(testset, batch_size=32, shuffle=False, follow_batch=['x_src', 'x_dst']):
        out = model(b)
        probs += torch.softmax(out, 1)[:, 1].tolist()
        preds += out.argmax(1).tolist()

te, y = load('dataset/plant/plant_test.fa', 'dataset/plant/plant_test_label')
tr, ytr = load('dataset/plant/plant_train.fa', 'dataset/plant/plant_train_label')
tr_k = [(acc(h), kmers(s), l) for (h, s), l in zip(tr, ytr)]

# --- 2. Containment ---
cont = []
for (h, s), l in zip(te, y):
    k = kmers(s)
    best = max(tr_k, key=lambda t: len(k & t[1]))
    cont.append((acc(h), len(k & best[1]) / max(1, len(k)), best[0], best[2]))

print(f"=== {K}-mer containment: test -> egitim ===")
for t in THRESHOLDS:
    np_ = sum(1 for c, l in zip(cont, y) if l == 1 and c[1] >= t)
    nn_ = sum(1 for c, l in zip(cont, y) if l == 0 and c[1] >= t)
    print(f"  >= {t:.1f}: pozitif {np_}/{sum(y)} | negatif {nn_}/{len(y) - sum(y)}")

print(f"\n=== Sizan pozitifler (>= {MAIN_T}) ===")
leaked = [i for i, (c, l) in enumerate(zip(cont, y)) if l == 1 and c[1] >= MAIN_T]
for i in sorted(leaked, key=lambda i: -cont[i][1]):
    a, f, b, bl = cont[i]
    print(f"  {a:14} {f:.2f} <- {b:14} (egitim etiketi {bl}) | p={probs[i]:.3f} | {'TP' if preds[i] == 1 else 'FN'}")

# --- 3. Sizan vs temiz pozitiflerde basari ---
pos_idx = [i for i, l in enumerate(y) if l == 1]
clean_pos = [i for i in pos_idx if i not in leaked]
tp_leak = sum(preds[i] for i in leaked)
tp_clean = sum(preds[i] for i in clean_pos)
tp_all = tp_leak + tp_clean
# H0: TP'ler pozitifler arasinda rastgele dagiliyor. P(sizan grupta >= tp_leak TP)
p_h = hypergeom.sf(tp_leak - 1, len(pos_idx), tp_all, len(leaked))
print(f"\nSizan pozitif TP: {tp_leak}/{len(leaked)} | Temiz pozitif TP: {tp_clean}/{len(clean_pos)}")
print(f"Hipergeometrik tek-yonlu p = {p_h:.3f}")

# --- 4. Metrikler + bootstrap %95 GA ---
def report(name, idx):
    yy = [y[i] for i in idx]; pp = [probs[i] for i in idx]; pr = [preds[i] for i in idx]
    lo, hi = boot_auc(yy, pp)
    tp = sum(1 for a, b in zip(yy, pr) if a == 1 and b == 1)
    print(f"{name:10} n={len(idx):3} ({sum(yy)} poz) | AUROC {roc_auc_score(yy, pp):.3f} [%95 GA {lo:.3f}-{hi:.3f}] "
          f"| MCC {matthews_corrcoef(yy, pr):.3f} | Sens {tp}/{sum(yy)}")

print()
report("Tum test", list(range(len(y))))
report("Sizintisiz", [i for i in range(len(y)) if i not in leaked])
