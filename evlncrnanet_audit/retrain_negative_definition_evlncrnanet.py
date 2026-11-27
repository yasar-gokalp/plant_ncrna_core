"""
retrain_negative_definition_evlncrnanet.py - 5-fold StratifiedGroupKFold EVlncRNA-net training
across the 3 negative-definition conditions (N1, N2a, N2b; each 84 pos + 84 neg = 168 sequences),
matching run_negative_definition_benchmark.py splits and sampling (seed=42) identically.

Preserves model/plant.ckpt untouched.
Saves fold checkpoints to model/neg_def_evlncrnanet/{N1,N2a,N2b}/fold_{0..4}.ckpt
and out-of-fold predictions to negative_definition_evlncrnanet_oof.csv.
"""

import copy
import os
import random
import re
import sys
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

CORE_DIR = "/home/yasar/Desktop/plant_ncrna_core"
if CORE_DIR not in sys.path:
    sys.path.insert(0, CORE_DIR)
from utils import clean_id, load_fasta, merged_groups

SET_A_DIR = "/home/yasar/Desktop/EVlncRNA_net/EVLncRNA-net/dataset/plant"
SET_A_GROUPS = os.path.join(CORE_DIR, "data/raw/set_A_groups.csv")
SET_B_CSV = os.path.join(CORE_DIR, "data/raw/strictly_matched_cohort.csv")
SET_B_FASTA = os.path.join(CORE_DIR, "data/raw/cohort_84_pairs.fa")
GFF_PATH = os.path.join(CORE_DIR, "data/raw/Araport11.gff3")

CKPT_ROOT = "/data/evlncrnanet_ckpt/neg_def"
OOF_CSV = "negative_definition_evlncrnanet_oof.csv"

K = 3
D = 3
MAX_LEN = 4000
BATCH_SIZE = 16
EPOCHS = 20
LR = 1e-3
SEED = 42
N_SAMPLE = 84
N_THREADS = int(os.environ.get("OMP_NUM_THREADS", "4"))


def read_set_a_fasta(path):
    seqs, cur = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                h = line[1:].split()[0]
                parts = h.split("|")
                cur = parts[3] if len(parts) >= 4 else h
                seqs[cur] = []
            else:
                seqs[cur].append(line.upper())
    return {k: "".join(v).replace("U", "T") for k, v in seqs.items()}


def parse_gff3_biotypes(gff_path):
    tx_bio, gene_bio = {}, {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            ftype, attr = parts[2], parts[8]
            m_id = re.search(r"ID=([^;]+)", attr)
            m_bio = re.search(r"biotype=([^;]+)", attr)
            if m_id:
                cid = clean_id(m_id.group(1))
                b = m_bio.group(1) if m_bio else ftype
                if ftype in ("gene", "ncRNA_gene"):
                    gene_bio[cid] = b
                elif ftype not in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR", "chromosome"):
                    tx_bio[cid] = b
    return tx_bio, gene_bio


def pad_one_hot(seq, max_length=MAX_LEN):
    """Same one-hot encoding as data_pro.py (A=0, C=1, G=2, T=3, padded to 4000x4 int8)."""
    seq = seq.upper().replace("U", "T")
    base_dict = {"A": 0, "C": 1, "G": 2, "T": 3}
    n = min(len(seq), max_length)
    arr = np.zeros((max_length, 4), dtype=np.int8)
    for i in range(n):
        idx = base_dict.get(seq[i])
        if idx is not None:
            arr[i, idx] = 1
    return arr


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


def build_graphs(seqs, labels, threads=4):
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

    other_features = np.stack([pad_one_hot(s, MAX_LEN) for s in seqs], axis=0)
    return GraphDataset(pnode_feature, fnode_feature, other_features, edge, labels).process()


def evaluate_loader(loader, model, device, criterion):
    model.eval()
    loss_sum, n_batches = 0.0, 0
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


def bootstrap_auc_ci(y, probs, n_boot=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    y, probs = np.asarray(y), np.asarray(probs)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals.append(roc_auc_score(y[idx], probs[idx]))
    return np.percentile(vals, [2.5, 97.5])


def run_condition(cond_key, cond_name, ids, seqs, y, groups, device):
    ckpt_dir = os.path.join(CKPT_ROOT, cond_key)
    os.makedirs(ckpt_dir, exist_ok=True)

    t0 = time.time()
    print(f"\n{'='*76}", flush=True)
    print(f"[{cond_key}] {cond_name} | n={len(seqs)} (pos={y.sum()}, neg={(1-y).sum()}) | groups={len(np.unique(groups))}", flush=True)
    print(f"{'='*76}", flush=True)
    dataset = build_graphs(seqs, y.astype(np.int64), threads=N_THREADS)
    print(f"  Graph + one-hot encoding done in {time.time() - t0:.1f}s.", flush=True)

    outer_cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    oof_probs = np.zeros(len(y), dtype=float)
    oof_preds = np.zeros(len(y), dtype=int)
    oof_folds = np.full(len(y), -1, dtype=int)

    fold_aucs, fold_mccs = [], []
    cond_start = time.time()

    for fold, (train_idx, test_idx) in enumerate(outer_cv.split(np.zeros(len(y)), y, groups)):
        assert not (set(groups[train_idx]) & set(groups[test_idx])), "Group leakage detected!"
        set_seed(99 + fold)

        # Group-aware inner validation (~1/6 of outer train = ~16.7%)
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
            label_num=2, K=K, d=D, node_hidden_dim=3, other_feature_dim=128, other_feature_dim_in=MAX_LEN
        ).to(device)
        criterion = FocalLoss()
        ckpt_path = os.path.join(ckpt_dir, f"fold_{fold}.ckpt")
        fold_start = time.time()

        if os.path.exists(ckpt_path):
            print(f"  --- {cond_key} Fold {fold+1}/5 | Resuming from existing checkpoint {ckpt_path} ---", flush=True)
            best_state = torch.load(ckpt_path, map_location=device)
            net.load_state_dict(best_state)
            best_epoch = -1
            # os.remove(ckpt_path)
        else:
            optimizer = optim.Adam(net.parameters(), lr=LR)
            scheduler = torch.optim.lr_scheduler.StepLR(optimizer, step_size=2, gamma=0.5)

            best_val_loss = float("inf")
            best_state = None
            best_epoch = -1

            print(
                f"  --- {cond_key} Fold {fold+1}/5 | tr={len(tr_ds)} val={len(val_ds)} te={len(te_ds)} ---",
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

                if (cond_key == "N1" and fold == 0) or epoch in (1, 10, EPOCHS) or epoch == best_epoch:
                    print(
                        f"    {cond_key} F{fold+1} Ep {epoch:02d}/{EPOCHS} ({ep_dt:.1f}s) | "
                        f"tr_loss={tr_loss_sum/max(n_b,1):.4f} tr_acc={tr_correct/max(tr_total,1):.3f} | "
                        f"val_loss={val_loss:.4f} val_acc={val_acc:.3f} val_auc={val_auc:.3f} | lr={lr_now:.1e}",
                        flush=True,
                    )

            torch.save(best_state, ckpt_path)
            print(f"  [SAVED] Checkpoint saved to {ckpt_path}", flush=True)
            net.load_state_dict(best_state)

        _, ty, tprobs, tpreds = evaluate_loader(te_loader, net, device, criterion)
        oof_probs[test_idx] = tprobs
        oof_preds[test_idx] = tpreds
        oof_folds[test_idx] = fold

        f_auc = roc_auc_score(ty, tprobs)
        f_mcc = matthews_corrcoef(ty, tpreds)
        tn, fp, fn, tp = confusion_matrix(ty, tpreds).ravel()
        fold_aucs.append(f_auc)
        fold_mccs.append(f_mcc)
        print(
            f"  => {cond_key} Fold {fold+1} DONE in {(time.time()-fold_start)/60:.1f}m (best ep {best_epoch}) | "
            f"AUROC={f_auc:.4f} | MCC={f_mcc:.4f} | Sens={tp/(tp+fn):.4f} ({tp}/{tp+fn}) | Spec={tn/(tn+fp):.4f} ({tn}/{tn+fp})",
            flush=True,
        )

    pooled_auc = roc_auc_score(y, oof_probs)
    ci_lo, ci_hi = bootstrap_auc_ci(y, oof_probs)
    pooled_mcc = matthews_corrcoef(y, oof_preds)
    tn, fp, fn, tp = confusion_matrix(y, oof_preds).ravel()
    sens = tp / (tp + fn)
    spec = tn / (tn + fp)

    oof_df = pd.DataFrame({
        "condition": cond_key,
        "id": ids,
        "label": y,
        "group": groups,
        "fold": oof_folds,
        "prob": oof_probs,
        "pred": oof_preds,
    })

    summary = {
        "Koşul": f"{cond_key} ({cond_name})",
        "Grup": len(np.unique(groups)),
        "5-Fold AUROC (ort ± SS)": f"{np.mean(fold_aucs):.4f} ± {np.std(fold_aucs):.4f}",
        "Pooled OOF AUROC [%95 GA]": f"{pooled_auc:.4f} [{ci_lo:.4f}, {ci_hi:.4f}]",
        "MCC": f"{pooled_mcc:.4f}",
        "Sensitivity": f"{sens:.4f} ({tp}/{tp+fn})",
        "Specificity": f"{spec:.4f} ({tn}/{tn+fp})",
        "Süre (dk)": f"{(time.time()-cond_start)/60:.1f}",
    }
    return oof_df, summary


def main():
    torch.set_num_threads(N_THREADS)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"EVlncRNA-net Negative Definition Benchmark | device={device} | threads={N_THREADS}", flush=True)

    # Load Set B (N1) & fixed 84 positives
    cohort_b = pd.read_csv(SET_B_CSV)
    seqs_b = {k: v.replace("U", "T") for k, v in load_fasta(SET_B_FASTA).items()}
    cohort_b["seq"] = cohort_b["id"].map(seqs_b)
    pos_df = cohort_b[cohort_b["label"] == 1].reset_index(drop=True)

    # Load Set A Arabidopsis negatives (identical to run_negative_definition_benchmark.py)
    set_a_seqs = {}
    for split in ("train", "test"):
        set_a_seqs.update(read_set_a_fasta(os.path.join(SET_A_DIR, f"plant_{split}.fa")))

    set_a = pd.read_csv(SET_A_GROUPS)
    ath_neg = set_a[(set_a["label"] == 0) & (set_a["species"] == "Arabidopsis thaliana")].copy()
    ath_neg["seq"] = ath_neg["id"].map(set_a_seqs)

    tx_bio, gene_bio = parse_gff3_biotypes(GFF_PATH)
    ath_neg["biotype"] = [
        tx_bio.get(r["id"]) or gene_bio.get(r["group"]) or "unknown"
        for _, r in ath_neg.iterrows()
    ]

    raw_n2a = ath_neg[ath_neg["biotype"] == "lncRNA"].reset_index(drop=True)
    raw_n2b = ath_neg[ath_neg["biotype"] == "protein_coding"].reset_index(drop=True)

    rng = np.random.default_rng(SEED)
    neg_n2a = raw_n2a.iloc[rng.choice(len(raw_n2a), size=N_SAMPLE, replace=False)].reset_index(drop=True)
    neg_n2b = raw_n2b.iloc[rng.choice(len(raw_n2b), size=N_SAMPLE, replace=False)].reset_index(drop=True)

    conditions = [
        (
            "N2a",
            "HT lncRNA",
            pos_df["id"].tolist() + neg_n2a["id"].tolist(),
            pos_df["seq"].tolist() + neg_n2a["seq"].tolist(),
            np.array([1] * N_SAMPLE + [0] * N_SAMPLE),
            np.array(pos_df["locus"].tolist() + neg_n2a["group"].tolist()),
        ),
    ]

    existing_oof = pd.read_csv(OOF_CSV) if os.path.exists(OOF_CSV) else pd.DataFrame()
    all_oofs = []
    summaries = []
    t_all = time.time()

    for cond_key, cond_name, ids, seqs, y, groups in conditions:
        if False and not existing_oof.empty and (existing_oof["condition"] == cond_key).sum() == len(y):
            oof_df = existing_oof[existing_oof["condition"] == cond_key].reset_index(drop=True)
            fold_aucs = [
                roc_auc_score(oof_df.loc[oof_df["fold"] == f, "label"], oof_df.loc[oof_df["fold"] == f, "prob"])
                for f in sorted(oof_df["fold"].unique())
            ]
            pooled_auc = roc_auc_score(oof_df["label"], oof_df["prob"])
            ci_lo, ci_hi = bootstrap_auc_ci(oof_df["label"].values, oof_df["prob"].values)
            pooled_mcc = matthews_corrcoef(oof_df["label"], oof_df["pred"])
            tn, fp, fn, tp = confusion_matrix(oof_df["label"], oof_df["pred"]).ravel()
            summary = {
                "Koşul": f"{cond_key} ({cond_name})",
                "Grup": len(np.unique(groups)),
                "5-Fold AUROC (ort ± SS)": f"{np.mean(fold_aucs):.4f} ± {np.std(fold_aucs):.4f}",
                "Pooled OOF AUROC [%95 GA]": f"{pooled_auc:.4f} [{ci_lo:.4f}, {ci_hi:.4f}]",
                "MCC": f"{pooled_mcc:.4f}",
                "Sensitivity": f"{tp/(tp+fn):.4f} ({tp}/{tp+fn})",
                "Specificity": f"{tn/(tn+fp):.4f} ({tn}/{tn+fp})",
                "Süre (dk)": "resumed",
            }
            print(f"[{cond_key}] Reusing completed OOF predictions from {OOF_CSV} (5-fold AUROC: {np.mean(fold_aucs):.4f}).", flush=True)
            all_oofs.append(oof_df)
            summaries.append(summary)
            continue

        oof_df, summary = run_condition(cond_key, cond_name, ids, seqs, y, groups, device)
        all_oofs.append(oof_df)
        summaries.append(summary)
        # Write incremental OOF CSV after each condition finishes
        pd.concat(all_oofs, ignore_index=True).to_csv(OOF_CSV, index=False)

    res_df = pd.DataFrame(summaries)
    print("\n" + "=" * 105, flush=True)
    print(f"EVlncRNA-net NEGATIVE DEFINITION SUMMARY (Total runtime: {(time.time()-t_all)/60:.1f} min)", flush=True)
    print("=" * 105, flush=True)
    print(res_df.to_string(index=False), flush=True)
    print("=" * 105, flush=True)
    print(f"Saved OOF predictions: {OOF_CSV} (model/plant.ckpt untouched)", flush=True)


if __name__ == "__main__":
    main()
