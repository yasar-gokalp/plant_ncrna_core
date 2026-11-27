import torch
import numpy as np
from sklearn.metrics import classification_report, confusion_matrix, matthews_corrcoef, roc_auc_score
from train import Biodata
from model import mynet
from torch_geometric.loader import DataLoader

device = torch.device('cpu')

# Model yükleme
model = mynet(label_num=2, K=3, d=3, node_hidden_dim=3, other_feature_dim=128, other_feature_dim_in=4000).to(device)
checkpoint = torch.load('model/plant.ckpt', map_location=device)
model.load_state_dict(checkpoint)
model.eval()

# Test verisini yükleme ve kodlama
data = Biodata(fasta_file='dataset/plant/plant_test.fa', feature_file='dataset/plant/test_fea.npz', K=3, d=3)
testset = data.encode(thread=4)

with open('dataset/plant/plant_test_label', 'r') as f:
    labels = [int(x.strip()) for x in f.readlines()]

loader = DataLoader(testset, batch_size=32, shuffle=False, follow_batch=['x_src', 'x_dst'])

all_preds = []
all_probs = []

with torch.no_grad():
    for batch in loader:
        batch = batch.to(device)
        out = model(batch)
        probs = torch.softmax(out, dim=1)[:, 1]
        preds = out.argmax(dim=1)
        
        all_probs.extend(probs.cpu().numpy().tolist())
        all_preds.extend(preds.cpu().numpy().tolist())

# Metrikleri hesaplama
cm = confusion_matrix(labels, all_preds)
tn, fp, fn, tp = cm.ravel()
mcc = matthews_corrcoef(labels, all_preds)
auc = roc_auc_score(labels, all_probs)

print("\n" + "="*50)
print("             EVlncRNA-net BITKI TEST SONUÇLARI")
print("="*50)
print(f"Karmaşıklık Matrisi (Confusion Matrix):")
print(f"TN: {tn} | FP: {fp}  (Toplam Negatif: 64)")
print(f"FN: {fn} | TP: {tp}  (Toplam Pozitif: 32)")
print("-" * 50)
print(f"Sensitivity / Recall (Pozitif Doğruluğu) : {tp / (tp + fn):.4f}")
print(f"Specificity (Negatif Doğruluğu)         : {tn / (tn + fp):.4f}")
print(f"Accuracy (Genel Doğruluk)               : {(tp + tn) / len(labels):.4f}")
print(f"MCC (Matthews Correlation Coef)         : {mcc:.4f}")
print(f"AUROC (ROC-AUC Skoru)                   : {auc:.4f}")
print("="*50)
print("\nDetaylı Sınıflandırma Raporu:")
print(classification_report(labels, all_preds, target_names=['Negatif (0)', 'Pozitif (1)'], digits=4))
