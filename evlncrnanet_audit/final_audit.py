import torch
import numpy as np
from collections import Counter
from Bio import SeqIO
from sklearn.metrics import matthews_corrcoef, roc_auc_score
from train import Biodata
from model import mynet
from torch_geometric.loader import DataLoader

device = torch.device('cpu')
model = mynet(label_num=2, K=3, d=3, node_hidden_dim=3, other_feature_dim=128, other_feature_dim_in=4000).to(device)
model.load_state_dict(torch.load('model/plant.ckpt', map_location=device))
model.eval()

data = Biodata(fasta_file='dataset/plant/plant_test.fa', feature_file='dataset/plant/test_fea.npz', K=3, d=3)
testset = data.encode(thread=4)
labels = [int(x.strip()) for x in open('dataset/plant/plant_test_label')]
headers = [s.id for s in SeqIO.parse('dataset/plant/plant_test.fa', 'fasta')]

loader = DataLoader(testset, batch_size=32, shuffle=False, follow_batch=['x_src', 'x_dst'])
preds, probs = [], []
with torch.no_grad():
    for batch in loader:
        out = model(batch.to(device))
        probs.extend(torch.softmax(out, dim=1)[:, 1].cpu().numpy().tolist())
        preds.extend(out.argmax(dim=1).cpu().numpy().tolist())

# 1. Sızan 7 pozitifin kontrolü
leaked_ids = [
    "XR_969892.1", "NR_141636.1", "NR_141631.1", "NR_140774.1",
    "NR_144091.1", "NR_143950.1", "NR_143714.1"
]

print("=== 1. SIZAN 7 TEST POZİTİFİNİN TAHMİN SONUÇLARI ===")
clean_idx = []
leaked_tp = 0
for i, (h, y, p, pr) in enumerate(zip(headers, labels, preds, probs)):
    if any(lid in h for lid in leaked_ids):
        durum = "TP (Doğru)" if p == 1 else "FN (Kaçırdı)"
        if p == 1: leaked_tp += 1
        print(f"  {h:<32} | Olasılık: {pr:.4f} | {durum}")
    else:
        clean_idx.append(i)
print(f"Toplam Sızan TP: {leaked_tp} / {len(leaked_ids)}")

# 2. Sızıntısız (n=89) metrikler
c_labels = [labels[i] for i in clean_idx]
c_preds = [preds[i] for i in clean_idx]
c_probs = [probs[i] for i in clean_idx]

tp = sum(1 for y, p in zip(c_labels, c_preds) if y == 1 and p == 1)
fn = sum(1 for y, p in zip(c_labels, c_preds) if y == 1 and p == 0)
print("\n=== 2. SIZINTISIZ TEST METRİKLERİ (25 Pozitif, 64 Negatif) ===")
print(f"Sensitivity : {tp / (tp + fn):.4f} ({tp}/25)")
print(f"MCC         : {matthews_corrcoef(c_labels, c_preds):.4f}")
print(f"AUROC       : {roc_auc_score(c_labels, c_probs):.4f}")

# 3. Test negatiflerinin (n=64) tür ön-ek dağılımı
neg_prefixes = Counter()
for h, y in zip(headers, labels):
    if y == 0:
        if h.startswith("AT"): neg_prefixes["Arabidopsis (AT)"] += 1
        elif h.startswith("Zm"): neg_prefixes["Zea mays (Zm)"] += 1
        elif h.startswith("Os"): neg_prefixes["Oryza sativa (Os)"] += 1
        elif h.startswith("Tr"): neg_prefixes["Triticum (Tr)"] += 1
        elif h.startswith("ENSRNA"): neg_prefixes["ENSRNA (Diğer ncRNA)"] += 1
        else: neg_prefixes[f"Diğer ({h[:8]})"] += 1

print("\n=== 3. TEST NEGATİFLERİNİN (n=64) TÜR DAĞILIMI ===")
for k, v in neg_prefixes.most_common():
    print(f"  {k:<24}: {v} (%{v/64*100:.1f})")
