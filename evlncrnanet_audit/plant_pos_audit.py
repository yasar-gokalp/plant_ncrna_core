import os as _os
if _os.environ.get("PNC_OFFLINE") == "1":
    raise SystemExit("[çevrimdışı] Bu denetim betiği NCBI'ya bağlanır; login düğümünde çalıştırın (bkz. TRUBA.md).")
import urllib.request
import xml.etree.ElementTree as ET
import numpy as np
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
from collections import defaultdict

def load_positives(fa_path, lbl_path):
    labels = [int(x.strip()) for x in open(lbl_path)]
    seqs = list(SeqIO.parse(fa_path, 'fasta'))
    pos = {}
    for s, l in zip(seqs, labels):
        if l == 1:
            parts = s.id.split('|')
            acc = parts[3] if len(parts) >= 4 else s.id
            pos[acc] = gc_fraction(s.seq) * 100
    return pos

train_pos = load_positives('dataset/plant/plant_train.fa', 'dataset/plant/plant_train_label')
test_pos = load_positives('dataset/plant/plant_test.fa', 'dataset/plant/plant_test_label')

all_accs = list(train_pos.keys()) + list(test_pos.keys())
meta = {}

# NCBI API'den 50'şerli paketler halinde çek
for i in range(0, len(all_accs), 50):
    batch = all_accs[i:i+50]
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id=" + ",".join(batch) + "&retmode=xml"
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req) as resp:
        root = ET.fromstring(resp.read())
    for doc in root.findall(".//DocSum"):
        acc, title = "", ""
        for item in doc.findall("Item"):
            if item.attrib.get("Name") == "AccessionVersion":
                acc = item.text
            elif item.attrib.get("Name") == "Title":
                title = item.text
        is_pred = "PREDICTED:" in title
        clean_title = title.replace("PREDICTED:", "").strip()
        words = clean_title.split()
        species = f"{words[0]} {words[1]}" if len(words) >= 2 else clean_title
        meta[acc] = (species, is_pred)

def summarize(name, pos_dict):
    sp_gc = defaultdict(list)
    pred_count = 0
    for acc, gc in pos_dict.items():
        sp, is_pred = meta.get(acc, ("Bilinmeyen", False))
        sp_gc[sp].append(gc)
        if is_pred:
            pred_count += 1
    print(f"\n=== {name} (Toplam Pozitif: {len(pos_dict)} | PREDICTED: {pred_count}) ===")
    for sp, gcs in sorted(sp_gc.items(), key=lambda x: len(x[1]), reverse=True):
        print(f"  {sp:<24} | n={len(gcs):<3} | GC Ort: {np.mean(gcs):.2f}% ± {np.std(gcs):.2f}% (Medyan: {np.median(gcs):.2f}%)")

summarize("EĞİTİM POZİTİFLERİ", train_pos)
summarize("TEST POZİTİFLERİ", test_pos)
