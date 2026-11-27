"""
retrain_plant_group_cv.py - 5-fold StratifiedGroupKFold retraining of EVlncRNA-net
on Set A (486 plant transcripts, 456 gene-level groups from set_A_groups.csv).

Preserves existing model/plant.ckpt untouched.
Saves fold checkpoints to model/plant_group_cv/fold_{0..4}.ckpt
and out-of-fold predictions to plant_group_cv_oof.csv.
"""

import copy
import os
import random
import time
from collections import Counter
from functools import partial
from multiprocessing import Pool

import numpy as np
import pandas as pd
import torch
import torch.optim as optim
from sklearn.metrics import confusion_matrix, matthews_corrcoef, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from torch.utils.data.sampler import WeightedRandomSampler
from torch_geometric.loader import DataLoader

from model import FocalLoss, mynet
from utilis import GraphDataset, matrix_encoding

GROUPS_CSV = "/home/yasar/Desktop/plant_ncrna_core/data/raw/set_A_groups.csv"
PLANT_DIR = "dataset/plant"
CKPT_DIR = "model/plant_group_cv"
OOF_CSV = "plant_group_cv_oof.csv"

K = 3
D = 3
BATCH_SIZE = 16
EPOCHS = 20
LR = 1e-3
SEED = 42
N_THREADS = int(os.environ.get("OMP_NUM_THREADS", "4"))


def extract_acc(header):
    parts = [x for x in header.split("|") if x]
    return parts[3] if len(parts) >= 4 else parts[0].split()[0]


def read_fasta_ordered(fa_path):
    with open(fa_path) as f:
        lines = [line.strip() for line in f if line.strip()]
    return [(extract_acc(lines[i][1:].split()[0]), lines[i + 1].upper()) for i in range(0, len(lines), 2)]


def safe_eval_bs(n, preferred=32):
    """Avoid 1-sample final batch (model.py squeeze() requires batch_size >= 2)."""
    bs = min(preferred, n)
    while bs > 2 and n % bs == 1:
        bs -= 1
    return bs


def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def build_all_graphs(seqs, labels, other_features, threads=4):
    edge = []
    for i in range(4 ** (K * 2)):
        a = i // (4 ** K)
        b = i % (4 ** K)
        edge.append([a, i])
        edge.append([b, i])
    edge = np.array(edge).T

    with Pool(threads) as pool:
        feature = np.array(pool.map(partial(matrix_encoding, K=K, d=D), seqs))

    pnode_feature = np.moveaxis(feature.reshape(-1, D, 4 ** (K * 2)), 1, 2)
    zero_layer = feature.reshape(-1, D, 4 ** K, 4 ** K)[:, 0, :, :]
    fnode_feature = np.sum(zero_layer, axis=2).reshape(-1, 4 ** K, 1)
    del zero_layer

    return GraphDataset(pnode_feature, fnode_feature, other_features, edge, labels).process()


def evaluate_loader(loader, model, device, criterion):
    model.eval()
    loss_sum = 0.0
    n_batches = 0
    probs_all, preds_all, labels_all = [], [], []
    with torch.no_grad():
        for batch in loader:
            batch = batch.to(device)
            out = model(batch)
            loss = criterion(out, batch.y)
            loss_sum += loss.item()
            n_batches += 1
            probs = torch.softmax(out, dim=1)[:, 1].cpu().numpy().tolist()
            preds = out.argmax(dim=1).cpu().numpy().tolist()
            probs_all.extend(probs)
            preds_all.extend(preds)
            labels_all.extend(batch.y.cpu().numpy().tolist())
    return loss_sum / max(n_batches, 1), np.array(labels_all), np.array(probs_all), np.array(preds_all)


def bootstrap_auc_ci(y, probs, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    probs = np.asarray(probs)
    pos = np.where(y == 1)[0]
    neg = np.where(y == 0)[0]
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals.append(roc_auc_score(y[idx], probs[idx]))
    return np.percentile(vals, [2.5, 97.5])


def main():
    torch.set_num_threads(N_THREADS)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    os.makedirs(CKPT_DIR, exist_ok=True)

    print(f"[1/4] Device: {device} | torch threads: {N_THREADS}", flush=True)
    groups_df = pd.read_csv(GROUPS_CSV)

    tr_recs = read_fasta_ordered(os.path.join(PLANT_DIR, "plant_train.fa"))
    te_recs = read_fasta_ordered(os.path.join(PLANT_DIR, "plant_test.fa"))
    all_recs = tr_recs + te_recs

    assert len(all_recs) == len(groups_df), f"Length mismatch: {len(all_recs)} vs {len(groups_df)}"
    for idx, ((acc, _), gid) in enumerate(zip(all_recs, groups_df["id"])):
        assert acc == gid, f"ID mismatch at row {idx}: {acc} vs {gid}"

    seqs = [s for _, s in all_recs]
    y = groups_df["label"].values.astype(np.int64)
    groups = groups_df["group"].values

    tr_fea = np.load(os.path.join(PLANT_DIR, "train_fea.npz"))["one"]
    te_fea = np.load(os.path.join(PLANT_DIR, "test_fea.npz"))["one"]
    other_features = np.concatenate([tr_fea, te_fea], axis=0)
    assert other_features.shape == (len(seqs), 4000, 4), f"Unexpected feature shape: {other_features.shape}"

    t0 = time.time()
    print(f"[2/4] Encoding {len(seqs)} plant graphs once (threads={N_THREADS})...", flush=True)
    dataset = build_all_graphs(seqs, y, other_features, threads=N_THREADS)
    print(f"      Graph encoding done in {time.time() - t0:.1f}s.", flush=True)

    outer_cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    oof_probs = np.zeros(len(y), dtype=float)
    oof_preds = np.zeros(len(y), dtype=int)
    oof_folds = np.full(len(y), -1, dtype=int)

    fold_aucs, fold_mccs, fold_sens, fold_specs = [], [], [], []
    cv_start = time.time()

    print("\n[3/4] Starting 5-fold StratifiedGroupKFold training...", flush=True)
    for fold, (train_idx, test_idx) in enumerate(outer_cv.split(np.zeros(len(y)), y, groups)):
        assert not (set(groups[train_idx]) & set(groups[test_idx])), "Group leakage detected!"
        set_seed(99 + fold)

        # Group-aware inner validation split (~1/6 of outer train) for val_loss checkpointing
        inner_cv = StratifiedGroupKFold(n_splits=6, shuffle=True, random_state=SEED + fold)
        in_tr_rel, in_val_rel = next(inner_cv.split(np.zeros(len(train_idx)), y[train_idx], groups[train_idx]))
        in_tr_idx = train_idx[in_tr_rel]
        in_val_idx = train_idx[in_val_rel]

        tr_ds = [dataset[i] for i in in_tr_idx]
        val_ds = [dataset[i] for i in in_val_idx]
        te_ds = [dataset[i] for i in test_idx]

        label_count = Counter(y[in_tr_idx].tolist())
        weights = [100.0 / label_count[int(dataset[i].y)] for i in in_tr_idx]
        sampler = WeightedRandomSampler(weights, num_samples=len(tr_ds), replacement=True)

        tr_loader = DataLoader(
            tr_ds, batch_size=BATCH_SIZE, sampler=sampler, drop_last=True, follow_batch=["x_src", "x_dst"]
        )
        val_loader = DataLoader(
            val_ds, batch_size=safe_eval_bs(len(val_ds)), shuffle=False, follow_batch=["x_src", "x_dst"]
        )
        te_loader = DataLoader(
            te_ds, batch_size=safe_eval_bs(len(te_ds)), shuffle=False, follow_batch=["x_src", "x_dst"]
        )

        net = mynet(
            label_num=2, K=K, d=D, node_hidden_dim=3, other_feature_dim=128, other_feature_dim_in=4000
        ).to(device)
        optimizer = optim.Adam(net.parameters(), lr=LR)
        scheduler = torch.optim.lr_scheduler.StepLR(optimizer, step_size=2, gamma=0.5)
        criterion = FocalLoss()

        best_val_loss = float("inf")
        best_state = None
        best_epoch = -1

        fold_start = time.time()
        print(
            f"\n--- Fold {fold + 1}/5 | train={len(tr_ds)} (pos={y[in_tr_idx].sum()}) "
            f"| val={len(val_ds)} (pos={y[in_val_idx].sum()}) | test={len(te_ds)} (pos={y[test_idx].sum()}) ---",
            flush=True,
        )

        for epoch in range(1, EPOCHS + 1):
            ep_t0 = time.time()
            net.train()
            tr_loss_sum, tr_correct, tr_total, n_b = 0.0, 0, 0, 0
            for batch in tr_loader:
                batch = batch.to(device)
                optimizer.zero_grad()
                out = net(batch)
                loss = criterion(out, batch.y)
                loss.backward()
                optimizer.step()

                tr_loss_sum += loss.item()
                tr_correct += (out.argmax(dim=1) == batch.y).sum().item()
                tr_total += batch.y.size(0)
                n_b += 1

            val_loss, vy, vprobs, vpreds = evaluate_loader(val_loader, net, device, criterion)
            val_acc = (vpreds == vy).mean()
            val_auc = roc_auc_score(vy, vprobs)
            ep_dt = time.time() - ep_t0

            if val_loss < best_val_loss:
                best_val_loss = val_loss
                best_state = copy.deepcopy(net.state_dict())
                best_epoch = epoch

            lr_now = scheduler.get_last_lr()[0]
            scheduler.step()

            if fold == 0 or epoch in (1, 5, 10, 15, EPOCHS) or epoch == best_epoch:
                print(
                    f"  Fold {fold + 1} Epoch {epoch:02d}/{EPOCHS} ({ep_dt:.1f}s) | "
                    f"tr_loss={tr_loss_sum / max(n_b, 1):.4f} tr_acc={tr_correct / max(tr_total, 1):.3f} | "
                    f"val_loss={val_loss:.4f} val_acc={val_acc:.3f} val_auc={val_auc:.3f} | lr={lr_now:.1e}",
                    flush=True,
                )

        ckpt_path = os.path.join(CKPT_DIR, f"fold_{fold}.ckpt")
        torch.save(best_state, ckpt_path)
        net.load_state_dict(best_state)

        _, ty, tprobs, tpreds = evaluate_loader(te_loader, net, device, criterion)
        oof_probs[test_idx] = tprobs
        oof_preds[test_idx] = tpreds
        oof_folds[test_idx] = fold

        f_auc = roc_auc_score(ty, tprobs)
        f_mcc = matthews_corrcoef(ty, tpreds)
        tn, fp, fn, tp = confusion_matrix(ty, tpreds).ravel()
        f_sens = tp / (tp + fn)
        f_spec = tn / (tn + fp)

        fold_aucs.append(f_auc)
        fold_mccs.append(f_mcc)
        fold_sens.append(f_sens)
        fold_specs.append(f_spec)

        print(
            f"  => Fold {fold + 1} DONE in {(time.time() - fold_start) / 60:.1f}m (best epoch {best_epoch}) | "
            f"AUROC={f_auc:.4f} | MCC={f_mcc:.4f} | Sens={f_sens:.4f} ({tp}/{tp + fn}) | Spec={f_spec:.4f} ({tn}/{tn + fp})",
            flush=True,
        )

    # Save OOF CSV
    out_df = groups_df.copy()
    out_df["fold"] = oof_folds
    out_df["prob"] = oof_probs
    out_df["pred"] = oof_preds
    out_df.to_csv(OOF_CSV, index=False)

    pooled_auc = roc_auc_score(y, oof_probs)
    ci_lo, ci_hi = bootstrap_auc_ci(y, oof_probs)
    pooled_mcc = matthews_corrcoef(y, oof_preds)
    tn, fp, fn, tp = confusion_matrix(y, oof_preds).ravel()
    pooled_sens = tp / (tp + fn)
    pooled_spec = tn / (tn + fp)

    print("\n" + "=" * 72, flush=True)
    print("[4/4] EVlncRNA-net 5-FOLD GENE-LEVEL GROUP-CV SUMMARY (Set A, 456 groups)", flush=True)
    print("=" * 72, flush=True)
    print(f"Total runtime               : {(time.time() - cv_start) / 60:.1f} min", flush=True)
    print(f"5-Fold AUROC (mean ± SD)    : {np.mean(fold_aucs):.4f} ± {np.std(fold_aucs):.4f}", flush=True)
    print(f"Pooled OOF AUROC [95% CI]   : {pooled_auc:.4f} [{ci_lo:.4f}, {ci_hi:.4f}]", flush=True)
    print(f"Pooled OOF MCC              : {pooled_mcc:.4f} (fold mean: {np.mean(fold_mccs):.4f} ± {np.std(fold_mccs):.4f})", flush=True)
    print(f"Pooled OOF Sensitivity      : {pooled_sens:.4f} ({tp}/{tp + fn})", flush=True)
    print(f"Pooled OOF Specificity      : {pooled_spec:.4f} ({tn}/{tn + fp})", flush=True)
    print(f"Confusion Matrix (OOF)      : TN={tn}, FP={fp}, FN={fn}, TP={tp}", flush=True)
    print(f"Saved OOF predictions       : {OOF_CSV}", flush=True)
    print(f"Saved fold checkpoints      : {CKPT_DIR}/fold_{{0..4}}.ckpt (model/plant.ckpt untouched)", flush=True)
    print("=" * 72, flush=True)


if __name__ == "__main__":
    main()
