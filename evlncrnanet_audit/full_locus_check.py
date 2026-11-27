import urllib.request, re

def get_accs(p):
    accs = []
    with open(p) as f:
        for line in f:
            if line.startswith('>'):
                parts = [x for x in line.strip()[1:].split('|') if x]
                acc = parts[3] if len(parts) >= 4 else parts[0].split()[0]
                accs.append(acc)
    return accs

test_ids = get_accs('tmp_te_pos.fa')
train_ids = get_accs('tmp_tr_pos.fa')
print(f"Test: {len(test_ids)}, Train: {len(train_ids)} (ornek: {test_ids[0]}, {train_ids[0]})")

all_ids = list(set(test_ids + train_ids))
gene_map = {}

for i in range(0, len(all_ids), 40):
    batch = all_ids[i:i+40]
    url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=' + ','.join(batch) + '&rettype=gb&retmode=text'
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    text = urllib.request.urlopen(req).read().decode()
    for rec in text.split('\n//\n'):
        ver = re.search(r'VERSION\s+(\S+)', rec)
        if not ver: continue
        acc = ver.group(1)
        gid = re.search(r'GeneID:(\d+)', rec)
        locus = re.search(r'/locus_tag="([^"]+)"', rec)
        gene = re.search(r'/gene="([^"]+)"', rec)
        id_val = f"GeneID:{gid.group(1)}" if gid else (f"Locus:{locus.group(1)}" if locus else (f"Gene:{gene.group(1)}" if gene else None))
        if id_val:
            gene_map[acc] = id_val

train_genes = {}
for x in train_ids:
    if x in gene_map:
        train_genes.setdefault(gene_map[x], []).append(x)

leaked = []
print(f"\nNCBI'dan eslesen toplam kayit: {len(gene_map)} / {len(all_ids)}")
print("--- SIZAN TEST POZITIFLERI (GEN DUZEYI) ---")
for tid in test_ids:
    g = gene_map.get(tid)
    if g and g in train_genes:
        leaked.append((tid, g, train_genes[g]))
        print(f"SIZINTI: {tid} -> {g} (Train: {', '.join(train_genes[g])})")

print(f"\nKesin sizan pozitif sayisi: {len(leaked)} / {len(test_ids)}")
