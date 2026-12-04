# Tool 1 ve kodlama-potansiyeli araçları, aynı 84+84 eşleşmiş kohort

| Araç                                 | Sorduğu soru                    |   AUROC | %95 GA (gen grubu)   |   Tool 1 ile Spearman ρ |
|:-------------------------------------|:--------------------------------|--------:|:---------------------|------------------------:|
| Tool 1 (Dinük RF, OOF)               | fonksiyonel vs eşleşmiş kontrol |   0.721 | [0.634, 0.801]       |                    1    |
| EVlncRNA-net (yeniden eğitildi, OOF) | fonksiyonel vs eşleşmiş kontrol |   0.733 | [0.658, 0.806]       |                    0.79 |
| CPC2 (1 − kodlama olasılığı)         | kodlar / kodlamaz               |   0.578 | [0.475, 0.674]       |                    0.24 |
| PlantLncBoost (lncRNA olasılığı)     | kodlar / kodlamaz               |   0.569 | [0.489, 0.644]       |                    0.13 |
| Konsensüs (CPC2+PLB ort.)            | kodlar / kodlamaz               |   0.588 | [0.489, 0.685]       |                    0.27 |

## Kodlamaz çağrı oranları

|                        |   pozitif (n=84) |   kontrol (n=84) |
|:-----------------------|-----------------:|-----------------:|
| CPC2 'kodlamaz'        |            0.988 |            0.952 |
| PlantLncBoost 'lncRNA' |            1     |            0.964 |
| Pfam alanı yok         |            0.917 |            0.988 |
| Konsensüs 'kodlamaz'   |            0.905 |            0.94  |

Konsensüs 'kodlamaz' alt kümesinde (poz 76, kontrol 79) Tool 1 AUROC 0.740 [0.650, 0.818] (tüm kohortta 0.721).

Eksik skor: {'cpc2_coding_prob': 0, 'plb_lnc_prob': 0}. Pfam: dahil.
