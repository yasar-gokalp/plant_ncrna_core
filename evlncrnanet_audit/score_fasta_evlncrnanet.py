"""
score_fasta_evlncrnanet.py — Arabidopsis'te eğitilmiş EVlncRNA-net checkpoint'i ile
herhangi bir FASTA'yı skorlar (patates/domates HT lncRNA, mRNA, ileride biber transkriptomu).

Girdi one-hot kodlaması data_pro.py ile aynıdır (A,C,G,T; 4000 nt'de kesme, sıfır dolgu;
belirsiz baz = sıfır satır). Etiket gerekmez.

Çalıştırma (EVLncRNA-net klasöründen, venv ile):
  python score_fasta_evlncrnanet.py --fasta /data/dicot/tomato_lnc.fa --out /data/dicot/tomato_lnc_evnet.csv
  [--ckpt /data/evlncrnanet_ckpt/ath_only/ath_only.ckpt]
Çıktı CSV: id, length, gc, prob
"""
import argparse

import numpy as np
import pandas as pd
import torch
from torch_geometric.loader import DataLoader

import retrain_plant_group_cv as RP
from model import FocalLoss, mynet

MAX_LEN = 4000


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.upper())
    return {k: "".join(v).replace("U", "T") for k, v in seqs.items()}


def pad_one_hot(seq):
    base = {"A": 0, "C": 1, "G": 2, "T": 3}
    arr = np.zeros((MAX_LEN, 4), dtype=np.int8)
    for i, b in enumerate(seq[:MAX_LEN]):
        j = base.get(b)
        if j is not None:
            arr[i, j] = 1
    return arr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ckpt", default="/data/evlncrnanet_ckpt/ath_only/ath_only.ckpt")
    ap.add_argument("--min-len", type=int, default=200)
    a = ap.parse_args()

    torch.set_num_threads(RP.N_THREADS)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    seqs = {k: v for k, v in read_fasta(a.fasta).items() if len(v) >= a.min_len}
    ids = list(seqs)
    if len(ids) < 2:
        raise SystemExit("En az 2 dizi gerekli.")
    print(f"{len(ids)} dizi (>= {a.min_len} nt) skorlanacak", flush=True)

    fea = np.stack([pad_one_hot(seqs[i]) for i in ids])
    ds = RP.build_all_graphs([seqs[i] for i in ids], np.zeros(len(ids), dtype=np.int64), fea, threads=RP.N_THREADS)
    loader = DataLoader(ds, batch_size=RP.safe_eval_bs(len(ds)), shuffle=False, follow_batch=["x_src", "x_dst"])

    net = mynet(label_num=2, K=RP.K, d=RP.D, node_hidden_dim=3, other_feature_dim=128,
                other_feature_dim_in=MAX_LEN).to(device)
    net.load_state_dict(torch.load(a.ckpt, map_location=device))
    _, _, probs, _ = RP.evaluate_loader(loader, net, device, FocalLoss())

    out = pd.DataFrame({
        "id": ids,
        "length": [len(seqs[i]) for i in ids],
        "gc": [(seqs[i].count("G") + seqs[i].count("C")) / len(seqs[i]) for i in ids],
        "prob": probs,
    })
    out.to_csv(a.out, index=False)
    print(f"Kaydedildi: {a.out} | p>=0.5 oranı: {(out.prob >= 0.5).mean():.3f}", flush=True)


if __name__ == "__main__":
    main()
