import torch
import numpy as np
from train import Biodata
from model import mynet
from torch_geometric.loader import DataLoader

device = torch.device('cpu')
model = mynet(label_num=2, K=3, d=3, node_hidden_dim=3, other_feature_dim=128, other_feature_dim_in=4000).to(device)
model.load_state_dict(torch.load('model/plant.ckpt', map_location=device))
model.eval()

data = Biodata(fasta_file='dataset/plant/plant_test.fa', feature_file='dataset/plant/test_fea.npz', K=3, d=3)
testset = data.encode(thread=4)

with open('dataset/plant/plant_test_label', 'r') as f:
    labels = [int(x.strip()) for x in f.readlines()]

headers = [line.strip() for line in open('dataset/plant/plant_test.fa') if line.startswith('>')]

loader = DataLoader(testset, batch_size=32, shuffle=False, follow_batch=['x_src', 'x_dst'])
preds = []
with torch.no_grad():
    for batch in loader:
        preds.extend(model(batch.to(device)).argmax(dim=1).cpu().numpy().tolist())

print("\n=== MODELİN KAÇIRDIĞI POZİTİFLER (FALSE NEGATIVE - YANLIŞ TAHMİN) ===")
for h, y_true, y_pred in zip(headers, labels, preds):
    if y_true == 1 and y_pred == 0:
        print(f"Pozitif ama Negatif Dedi: {h}")
