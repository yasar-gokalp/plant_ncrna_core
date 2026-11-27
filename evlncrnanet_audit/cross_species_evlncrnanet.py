"""
cross_species_evlncrnanet.py — EVlncRNA-net tür-dışı testi (3. adım).
Set A'nın Arabidopsis kısmında (128 poz / 282 neg) eğitir, Ath dışı 76 dizide skorlar.
Eğitim ayarları ve iç doğrulama yöntemi retrain_plant_group_cv.py ile birebir aynıdır
(gen-gruplu iç doğrulama ile val_loss checkpoint seçimi; test türlerine hiç bakılmaz).

Ath'de eğitilen model ATH_CKPT yoluna kaydedilir (varsayılan /data/evlncrnanet_ckpt/ath_only/ath_only.ckpt);
score_fasta_evlncrnanet.py bu checkpoint ile herhangi bir FASTA'yı skorlar.

Çıktılar:
  cross_species_evlncrnanet_scores.csv  (Ath dışı dizilerin skorları)
  --athcv verilirse ek olarak:
  cross_species_evlncrnanet_athcv.csv   (Ath içi 5-kat gen-gruplu CV OOF; referans, ~5x süre)

Çalıştırma (EVLncRNA-net klasöründen, venv ile):
  python cross_species_evlncrnanet.py            # tek eğitim
  python cross_species_evlncrnanet.py --athcv    # + Ath içi referans CV
"""
import copy
import os
import sys
import time
from collections import Counter

import numpy as np
import pandas as pd
import torch
import torch.optim as optim
from sklearn.model_selection import StratifiedGroupKFold
from torch.utils.data.sampler import WeightedRandomSampler
from torch_geometric.loader import DataLoader

import retrain_plant_group_cv as RP
from model import FocalLoss, mynet


def train_and_predict(dataset, y, groups, train_idx, pred_idx, device, seed, save_path=None):
    """retrain_plant_group_cv.py'deki eğitim döngüsünün aynısı; pred_idx üzerinde olasılık döndürür."""
    RP.set_seed(seed)
    inner = StratifiedGroupKFold(n_splits=6, shuffle=True, random_state=seed)
    in_tr_rel, in_val_rel = next(inner.split(np.zeros(len(train_idx)), y[train_idx], groups[train_idx]))
    in_tr, in_val = train_idx[in_tr_rel], train_idx[in_val_rel]

    tr_ds = [dataset[i] for i in in_tr]
    val_ds = [dataset[i] for i in in_val]
    pr_ds = [dataset[i] for i in pred_idx]
    cnt = Counter(y[in_tr].tolist())
    sampler = WeightedRandomSampler([100.0 / cnt[int(y[i])] for i in in_tr], num_samples=len(tr_ds), replacement=True)
    tr_loader = DataLoader(tr_ds, batch_size=RP.BATCH_SIZE, sampler=sampler, drop_last=True,
                           follow_batch=["x_src", "x_dst"])
    val_loader = DataLoader(val_ds, batch_size=RP.safe_eval_bs(len(val_ds)), shuffle=False,
                            follow_batch=["x_src", "x_dst"])
    pr_loader = DataLoader(pr_ds, batch_size=RP.safe_eval_bs(len(pr_ds)), shuffle=False,
                           follow_batch=["x_src", "x_dst"])

    net = mynet(label_num=2, K=RP.K, d=RP.D, node_hidden_dim=3, other_feature_dim=128,
                other_feature_dim_in=4000).to(device)
    opt = optim.Adam(net.parameters(), lr=RP.LR)
    sch = torch.optim.lr_scheduler.StepLR(opt, step_size=2, gamma=0.5)
    crit = FocalLoss()
    best_loss, best_state, best_ep = float("inf"), None, -1
    for ep in range(1, RP.EPOCHS + 1):
        net.train()
        for batch in tr_loader:
            batch = batch.to(device)
            opt.zero_grad()
            loss = crit(net(batch), batch.y)
            loss.backward()
            opt.step()
        vloss, *_ = RP.evaluate_loader(val_loader, net, device, crit)
        if vloss < best_loss:
            best_loss, best_state, best_ep = vloss, copy.deepcopy(net.state_dict()), ep
        sch.step()
    net.load_state_dict(best_state)
    if save_path:
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        torch.save(best_state, save_path)
        print(f"    checkpoint: {save_path}", flush=True)
    _, _, probs, _ = RP.evaluate_loader(pr_loader, net, device, crit)
    print(f"    best epoch {best_ep}, val_loss {best_loss:.4f}", flush=True)
    return probs


def main():
    do_athcv = "--athcv" in sys.argv
    torch.set_num_threads(RP.N_THREADS)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    g = pd.read_csv(RP.GROUPS_CSV)
    recs = RP.read_fasta_ordered(os.path.join(RP.PLANT_DIR, "plant_train.fa")) + \
        RP.read_fasta_ordered(os.path.join(RP.PLANT_DIR, "plant_test.fa"))
    assert [a for a, _ in recs] == g["id"].tolist(), "FASTA ve set_A_groups.csv sırası uyuşmuyor"
    y = g["label"].values.astype(np.int64)
    groups = g["group"].values
    ath = (g["species"] == "Arabidopsis thaliana").values

    fea = np.concatenate([np.load(os.path.join(RP.PLANT_DIR, f"{s}_fea.npz"))["one"] for s in ("train", "test")])
    t0 = time.time()
    dataset = RP.build_all_graphs([s for _, s in recs], y, fea, threads=RP.N_THREADS)
    print(f"Graf kodlama: {time.time() - t0:.0f}s | Ath eğitim: {y[ath].sum()} poz / {(1 - y[ath]).sum()} neg | "
          f"Ath dışı test: {(~ath).sum()} dizi", flush=True)

    ath_idx, other_idx = np.where(ath)[0], np.where(~ath)[0]
    print("[1] Ath'de eğit -> Ath dışında skorla", flush=True)
    probs = train_and_predict(dataset, y, groups, ath_idx, other_idx, device, seed=RP.SEED,
                              save_path=os.environ.get("ATH_CKPT", "/data/evlncrnanet_ckpt/ath_only/ath_only.ckpt"))
    out = g.iloc[other_idx][["id", "label", "species", "group"]].copy()
    out["prob"] = probs
    out.to_csv("cross_species_evlncrnanet_scores.csv", index=False)
    print("Kaydedildi: cross_species_evlncrnanet_scores.csv", flush=True)

    if do_athcv:
        print("[2] Ath içi 5-kat gen-gruplu CV (referans)", flush=True)
        oof = np.zeros(len(ath_idx))
        ya, ga = y[ath_idx], groups[ath_idx]
        for f, (tr, te) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=42).split(
                np.zeros(len(ath_idx)), ya, ga)):
            print(f"  fold {f + 1}/5", flush=True)
            oof[te] = train_and_predict(dataset, y, groups, ath_idx[tr], ath_idx[te], device, seed=99 + f)
        ref = g.iloc[ath_idx][["id", "label", "species", "group"]].copy()
        ref["prob"] = oof
        ref.to_csv("cross_species_evlncrnanet_athcv.csv", index=False)
        print("Kaydedildi: cross_species_evlncrnanet_athcv.csv", flush=True)


if __name__ == "__main__":
    main()
