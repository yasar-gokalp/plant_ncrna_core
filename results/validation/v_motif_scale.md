# Motif ölçek kalibrasyonu (Dinük(16), commit 03b099c)

Birim: |fark| / sınıf-içi birleşik SS (Ath Set A: 128 poz, 282 neg).
B alt kümesi: 124 pozitif, medyan uzunluk 824 nt, motif 10-mer.

- **Referans çizgi 1 (A, eşleştirilmemiş negatif):** ortalama 0.308 SD, en büyük 0.874 SD
- **Referans çizgi 2 (A2, eşleştirilmiş negatif):** ortalama 0.355 SD, en büyük 0.866 SD
- **Tür etkisi (C):** ortalama 0.412 SD, en büyük 0.933 SD (= sınıf etkisinin 1.3 katı)

| kopya | kapsam | ortalama SD | en büyük SD | A'nın katı | A2'nin katı |
|---|---|---|---|---|---|
| 1 | %1.2 | 0.050 | 0.134 | 0.16× | 0.14× |
| 2 | %2.4 | 0.101 | 0.276 | 0.33× | 0.28× |
| 4 | %4.9 | 0.200 | 0.561 | 0.65× | 0.56× |
| 8 | %9.7 | 0.399 | 1.102 | 1.29× | 1.12× |
| 16 | %19.4 | 0.815 | 2.157 | 2.64× | 2.30× |

Tam tablo (3-mer dahil): `results/validation/v_motif_scale.csv`
