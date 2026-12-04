import os as _os
if _os.environ.get("PNC_OFFLINE") == "1":
    raise SystemExit("[çevrimdışı] Bu denetim betiği NCBI'ya bağlanır; login düğümünde çalıştırın (bkz. TRUBA.md).")
import urllib.request, re, glob, os

def find_file(pattern):
    matches = glob.glob(pattern, recursive=True)
    return matches[0] if matches else None

# Olası yollar
test_file = find_file('**/plant*test*pos*.fa*') or find_file('**/*test*pos*.fa*')
train_file = find_file('**/plant*train*pos*.fa*') or find_file('**/*train*pos*.fa*')

if not test_file or not train_file:
    print("FASTA dosyalari bulunamadi. Mevcut FASTA listesi:")
    for f in glob.glob('**/*.fa*', recursive=True):
        print(" -", f)
    exit(1)

def get_ids(p):
    ids = []
    with open(p) as f:
        for line in f:
            if line.startswith('>'):
                ids.append(line.strip()[1:].split()[0])
    return ids

test_ids = get_ids(test_file)
train_ids = get_ids(train_file)
print(f"Test dosyasi: {test_file} ({len(test_ids)} dizi)")
print(f"Train dosyasi: {train_file} ({len(train_ids)} dizi)")

all_ids = list(set(test_ids + train_ids))
gene_map = {}

print("NCBI sorgulaniyor...")
for i in range(0, len(all_ids), 40):
    batch = all_ids[i:i+40]
    url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=' + ','.join(batch) + '&rettype=gb&retmode=text'
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    try:
        text = urllib.request.urlopen(req).read().decode()
        for rec in text.split('\n//\n'):
            ver = re.search(r'VERSION\s+(\S+)', rec)
            if not ver: continue
            acc = ver.group(1)
            gene = re.search(r'/gene=\"([^\"]+)\"', rec)
            locus = re.search(r'/locus_tag=\"([^\"]+)\"', rec)
            gid = re.search(r'GeneID:(\d+)', rec)
            
            id_val = None
            if gid: id_val = f'GeneID:{gid.group(1)}'
            elif locus: id_val = f'Locus:{locus.group(1)}'
            elif gene: id_val = f'Gene:{gene.group(1)}'
            
            if id_val:
                gene_map[acc] = id_val
    except Exception as e:
        print("Hata:", e)

train_genes = {gene_map[x] for x in train_ids if x in gene_map}
leaked = []

print("\n--- SIZAN TEST POZİTİFLERİ (GEN DÜZEYİ) ---")
for tid in test_ids:
    g = gene_map.get(tid)
    if g and g in train_genes:
        leaked.append((tid, g))
        print(f"SIZINTI: {tid} -> {g}")

print(f"\nKesin sizan pozitif sayisi: {len(leaked)} / {len(test_ids)}")
