#!/usr/bin/env bash
# fetch_refseq_lnc.sh — Bir RefSeq assembly'sinden lncRNA transkriptlerini indirir ve
# >=200 nt olanlardan sabit tohumla N tanesini örnekler.
# Kullanım: bash fetch_refseq_lnc.sh <GCF_accession> <çıktı_klasörü> [N=1000]
# Örnek:    bash fetch_refseq_lnc.sh GCF_034140825.1 data/external/refseq/refseq_rice 1000
set -euo pipefail
ACC=$1; OUT=$2; N=${3:-1000}
PY=${PY:-$HOME/Desktop/EVlncRNA_net/EVLncRNA-net/venv/bin/python}
mkdir -p "$OUT" && cd "$OUT"

P=${ACC:4:3}/${ACC:7:3}/${ACC:10:3}
B=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/$P
D=$(curl -s "$B/" | grep -o "${ACC}[^/\"]*" | head -1)
[ -z "$D" ] && { echo "Assembly klasörü bulunamadı: $B"; exit 1; }
echo "== $D"
# Yarım indirme koruması: önce .part'a indir, gzip -t ile doğrula, sonra aç ve atomik taşı.
# (Kesilen bir indirmeden kalan bozuk .gz / yarım açılmış dosya artık sessizce kullanılmaz.)
fetch() {  # $1 = hedef açık dosya adı (ör. X_rna.fna)
  local f=$1
  [ -s "$f" ] && return 0
  rm -f "$f.gz" "$f.gz.part" "$f.tmp"
  wget -q -O "$f.gz.part" "$B/$D/$f.gz"
  gzip -t "$f.gz.part" || { echo "Bozuk indirme: $f.gz (tekrar çalıştırın)"; rm -f "$f.gz.part"; exit 1; }
  gunzip -c "$f.gz.part" > "$f.tmp" && mv "$f.tmp" "$f" && rm -f "$f.gz.part"
}
fetch "${D}_rna.fna"
fetch "${D}_genomic.gff"

grep -P '\tlnc_RNA\t|ncrna_class=lncRNA' "${D}_genomic.gff" | grep -o 'transcript_id=[^;]*' \
  | cut -d= -f2 | sort -u > lnc_ids.txt
echo "lncRNA transkript ID: $(wc -l < lnc_ids.txt)"

"$PY" - "$D" "$N" <<'EOF'
import random, sys
D, N = sys.argv[1], int(sys.argv[2])
ids = set(open("lnc_ids.txt").read().split())
recs, cur = {}, None
for l in open(f"{D}_rna.fna"):
    l = l.strip()
    if l.startswith(">"):
        cur = l[1:].split()[0]; recs[cur] = [] if cur in ids else None
    elif recs.get(cur) is not None:
        recs[cur].append(l)
recs = {k: "".join(v).upper() for k, v in recs.items() if v is not None}
ok = {k: v for k, v in recs.items() if len(v) >= 200}
random.seed(42); pick = random.sample(sorted(ok), min(N, len(ok)))
open(f"lnc_{len(pick)}.fa", "w").write("".join(f">{i}\n{ok[i]}\n" for i in pick))
gc = [(ok[i].count("G") + ok[i].count("C")) / len(ok[i]) for i in pick]
L = sorted(len(ok[i]) for i in pick)
print(f"{len(recs)} lncRNA dizisi, {len(ok)} >=200 nt -> {len(pick)} örneklendi | "
      f"medyan uzunluk {L[len(L)//2]}, ort GC {sum(gc)/len(gc):.3f} -> lnc_{len(pick)}.fa")

# Tür arka planı: TÜM RefSeq transkriptlerinden (mRNA + ncRNA) 2000 rastgele, >=200 nt.
# Sorgulanan lncRNA örnekleminden bağımsız (o diziler hariç tutulur) -> normalizasyonda döngüsellik yok.
allr, cur = {}, None
for l in open(f"{D}_rna.fna"):
    l = l.strip()
    if l.startswith(">"):
        cur = l[1:].split()[0]; allr[cur] = []
    else:
        allr[cur].append(l)
allr = {k: "".join(v).upper() for k, v in allr.items()}
pool = sorted(k for k, v in allr.items() if len(v) >= 200 and k not in set(pick))
random.seed(7); bg = random.sample(pool, min(2000, len(pool)))
open("bg_2000.fa", "w").write("".join(f">{i}\n{allr[i]}\n" for i in bg))
bgc = [(allr[i].count("G") + allr[i].count("C")) / len(allr[i]) for i in bg]
print(f"Arka plan: {len(bg)} transkript (tüm tipler), ort GC {sum(bgc)/len(bgc):.3f} -> bg_2000.fa")
EOF
