import os as _os
if _os.environ.get("PNC_OFFLINE") == "1":
    raise SystemExit("[çevrimdışı] Bu denetim betiği NCBI'ya bağlanır; login düğümünde çalıştırın (bkz. TRUBA.md).")
import urllib.request
import xml.etree.ElementTree as ET
import numpy as np
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

def get_gc_stats(seqs, labels):
    pos_gc = [gc_fraction(s.seq) * 100 for s, l in zip(seqs, labels) if l == 1]
    neg_gc = [gc_fraction(s.seq) * 100 for s, l in zip(seqs, labels) if l == 0]
    return pos_gc, neg_gc

# 1. Eğitim seti GC dağılımı
train_labels = [int(x.strip()) for x in open('dataset/plant/plant_train_label')]
train_seqs = list(SeqIO.parse('dataset/plant/plant_train.fa', 'fasta'))
tr_pos_gc, tr_neg_gc = get_gc_stats(train_seqs, train_labels)

print("=== 1. EĞİTİM SETİ GC (%) DAĞILIMI ===")
print(f"Pozitif (n={len(tr_pos_gc)}): Medyan {np.median(tr_pos_gc):.2f}% | Ortalama {np.mean(tr_pos_gc):.2f}% ± {np.std(tr_pos_gc):.2f}%")
print(f"Negatif (n={len(tr_neg_gc)}): Medyan {np.median(tr_neg_gc):.2f}% | Ortalama {np.mean(tr_neg_gc):.2f}% ± {np.std(tr_neg_gc):.2f}%")

# 2. Test seti TP vs FN GC ve Tür Kontrolü
fn_accs = [
    "KJ731903.1", "KJ732080.1", "KJ732143.1", "NR_139742.1",
    "NR_143570.1", "NR_143947.1", "NR_144062.1", "NR_144287.1", "XR_561214.3"
]

test_labels = [int(x.strip()) for x in open('dataset/plant/plant_test_label')]
test_seqs = list(SeqIO.parse('dataset/plant/plant_test.fa', 'fasta'))

tp_gc, fn_gc = [], []
fn_info = {}

for s, l in zip(test_seqs, test_labels):
    if l == 1:
        gc = gc_fraction(s.seq) * 100
        matched = [acc for acc in fn_accs if acc in s.id]
        if matched:
            fn_gc.append(gc)
            fn_info[matched[0]] = (len(s.seq), gc)
        else:
            tp_gc.append(gc)

print("\n=== 2. TEST POZİTİFLERİ GC (%) DAĞILIMI ===")
print(f"Doğru Bilinenler / TP (n={len(tp_gc)}): Medyan {np.median(tp_gc):.2f}% | Ortalama {np.mean(tp_gc):.2f}% ± {np.std(tp_gc):.2f}%")
print(f"Kaçırılanlar / FN     (n={len(fn_gc)}): Medyan {np.median(fn_gc):.2f}% | Ortalama {np.mean(fn_gc):.2f}% ± {np.std(fn_gc):.2f}%")

# 3. Tüm 9 FN'nin NCBI tür sorgusu
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id=" + ",".join(fn_accs) + "&retmode=xml"
req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
with urllib.request.urlopen(req) as resp:
    root = ET.fromstring(resp.read())

print("\n=== 3. KAÇIRILAN 9 POZİTİFİN (FN) TAM LİSTESİ ===")
for doc in root.findall(".//DocSum"):
    acc, title = "", ""
    for item in doc.findall("Item"):
        if item.attrib.get("Name") == "AccessionVersion":
            acc = item.text
        elif item.attrib.get("Name") == "Title":
            title = item.text
    words = title.split()
    species = f"{words[0]} {words[1]}" if len(words) >= 2 else title
    length, gc = fn_info.get(acc, (0, 0.0))
    print(f"{acc:<12} | {species:<24} | Uzunluk: {length:<5} | GC: {gc:.2f}%")
