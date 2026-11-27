import subprocess
from Bio import SeqIO, Align

def write_pos(fa, lbl, out):
    seqs = [s for s, l in zip(SeqIO.parse(fa, 'fasta'), open(lbl)) if l.strip() == '1']
    SeqIO.write(seqs, out, 'fasta')
    return seqs

tr_pos = write_pos('dataset/plant/plant_train.fa', 'dataset/plant/plant_train_label', 'tmp_tr_pos.fa')
te_pos = write_pos('dataset/plant/plant_test.fa', 'dataset/plant/plant_test_label', 'tmp_te_pos.fa')

# 1. CD-HIT-EST-2D (%80 eşik)
subprocess.run(['cd-hit-est-2d', '-i', 'tmp_tr_pos.fa', '-i2', 'tmp_te_pos.fa', '-o', 'tmp_cdhit80', '-c', '0.80', '-n', '5', '-d', '0'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
kept = len(list(SeqIO.parse('tmp_cdhit80', 'fasta')))
print(f"=== CD-HIT-EST-2D (%80) ===")
print(f"Test pozitifleri: {len(te_pos)} | Eğitimle >=%80 eşleşen: {len(te_pos) - kept}")

# 2. Biopython ile her test pozitifi için eğitimdeki en yüksek dizi benzerliği (50-80% arası kontrol)
aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.match_score = 1
aligner.mismatch_score = 0
aligner.open_gap_score = -1
aligner.extend_gap_score = -0.5

print("\n=== EN YAKIN EĞİTİM HOMOLOĞU (GLOBAL IDENTITY %) ===")
hits = []
for te in te_pos:
    best_id, best_tr = 0.0, ""
    te_seq = str(te.seq).upper()[:1500] # hız için ilk 1500 nt
    for tr in tr_pos:
        tr_seq = str(tr.seq).upper()[:1500]
        # Uzunluk farkı çok büyükse atla (global identity %50'yi geçemez)
        if min(len(te_seq), len(tr_seq)) / max(len(te_seq), len(tr_seq)) < 0.45:
            continue
        score = aligner.score(te_seq, tr_seq)
        ident = (score / max(len(te_seq), len(tr_seq))) * 100
        if ident > best_id:
            best_id, best_tr = ident, tr.id
    hits.append((te.id, best_tr, best_id))

for thresh in [70, 60, 50]:
    c = sum(1 for _, _, idt in hits if idt >= thresh)
    print(f">= %{thresh} benzerliğe sahip test pozitifi: {c} / {len(te_pos)}")

print("\nEn yüksek benzerlikli ilk 10 çift:")
for te_id, tr_id, idt in sorted(hits, key=lambda x: x[2], reverse=True)[:10]:
    print(f"  {idt:5.1f}% | Test: {te_id[:25]} <-> Train: {tr_id[:25]}")
