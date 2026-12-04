# plant_ncrna_core: EVlncRNA-net Denetim ve Doğrulama Raporu

| Denetim Boyutu (Test) | Deney Koşulu / Model | Sonuç (AUROC [%95 GA]) | Bilimsel Yorum / Kanıt |
| :--- | :--- | :--- | :--- |
| **1. Veri Sızıntısı (Homoloji/Leakage)** | `B→A` Normal Aktarım | **0.740** [0.69 – 0.79] | Eğitim ve test kümeleri arasında k-mer benzerliği varken sahte başarı yüksek. |
| | `B→A` Sızıntısız (12-mer filtreli) | **0.599** [0.52 – 0.68] | Dizi benzerliği ve gen ailesi sızıntısı izole edilince model rastlantısal banda çöker. |
| **2. Boyutsal Kestirme (Shortcut Bias)** | N2b (mRNA) - Salt Boyut+GC | **0.846** [0.78 – 0.90] | Dizi okumadan sırf transkript uzunluğundan 0.85 AUROC üretilir (literatür yanılgısı). |
| | N2a (HT lncRNA) - Salt Boyut+GC | **0.810** [0.74 – 0.88] | Yüksek verimli lncRNA negatiflerinde boyut ezberi devam eder. |
| | N1 (Eşlenmiş ncRNA) - Salt Boyut+GC | **0.467** [0.37 – 0.56] | Boyut ve GC eşitlenince (SMD < 0.15) kestirme sıfırlanır, yazı tura seviyesine iner. |
| **3. Model Eşdeğerliği (N1 Kıyası)** | EVlncRNA-net (Derin Öğrenme) | **0.733** | 10 milyon parametreli çift yönlü LSTM/CNN mimarisi. |
| | Dinükleotid RF (16 Baz Tabanı) | **0.721** (OOF: 0.721±0.019) | Sadece 16 ikili baz frekansı sayan ilkel model. |
| | **Fark (Δ AUROC) & Güven Aralığı** | **+0.012** [-0.053, +0.076] | Bootstrap aralığı sıfırı keser ($p > 0.05$); derin öğrenme üstünlüğü istatistiksel olarak yoktur. |

---
**Özet:** Modelin başarısı derin biyolojik örüntülerden değil; veri sızıntısı, transkript boyutu ve basit ikili baz sayımlarından kaynaklanmaktadır.
