import torch
import numpy as np
from sklearn.metrics import classification_report, confusion_matrix, matthews_corrcoef, roc_auc_score
from train import Biodata
from model import mynet
from torch_geometric.loader import DataLoader

device = torch.device('cpu')

# İnsan modeli: fnode_nn=False, node_hidden_dim=3, other_feature_dim_in=2000
model = mynet(label_num=2, K=3, d=3, node_hidden_dim=3, fnode_nn=False, other_feature_dim=128, other_feature_dim_in=2000).to(device)
checkpoint = torch.load('model/human.ckpt', map_location=device)
model.load_state_dict(checkpoint)
model.eval()

data = Biodata(fasta_file='dataset/human/human_test.fa', feature_file='dataset/human/test_fea.npz', K=3, d=3)
testset = data.encode(thread=4)

with open('dataset/human/human_test_label', 'r') as f:
    labels = [int(x.strip()) for x in f.readlines()]

loader = DataLoader(testset, batch_size=64, shuffle=False, follow_batch=['x_src', 'x_dst'])

all_preds, all_probs = [], []

with torch.no_grad():
    for batch in loader:
        batch = batch.to(device)
        out = model(batch)
        all_probs.extend(torch.softmax(out, dim=1)[:, 1].cpu().numpy().tolist())
        all_preds.extend(out.argmax(dim=1).cpu().numpy().tolist())

cm = confusion_matrix(labels, all_preds)
tn, fp, fn, tp = cm.ravel()
mcc = matthews_corrcoef(labels, all_preds)
auc = roc_auc_score(labels, all_probs)

print("\n" + "="*50)
print("             EVlncRNA-net İNSAN TEST SONUÇLARI")
print("="*50)
print(f"Toplam Test Örneği: {len(labels)}")
print(f"TN: {tn} | FP: {fp}  (Negatif Toplam: {tn+fp})")
print(f"FN: {fn} | TP: {tp}  (Pozitif Toplam: {tp+fn})")
print("-" * 50)
print(f"Sensitivity / Recall : {tp / (tp + fn):.4f}")
print(f"Specificity          : {tn / (tn + fp):.4f}")
print(f"Accuracy             : {(tp + tn) / len(labels):.4f}")
print(f"MCC                  : {mcc:.4f}")
print(f"AUROC                : {auc:.4f}")
print("="*50)
print(classification_report(labels, all_preds, target_names=['Negatif (0)', 'Pozitif (1)'], digits=4))
