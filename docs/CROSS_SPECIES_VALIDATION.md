# Türler arası doğrulama ön-kaydı (V5–V7)

**Dondurulma tarihi: 19 Aralık 2026, 00:30 (Europe/Istanbul).**
Bu belge, aşağıdaki hiçbir koşu yapılmadan önce yazılıp commit'lendi. Kriterler sonuçlar görüldükten
sonra değiştirilmez; gerekirse tarihli "değişiklik" olarak eklenir ve eski hali silinmez.

Plan: [Denetim aracının türler arası doğrulanması (V5–V7)](https://claude.ai/artifact/SxwWcZhbrFVqLepRsVyeSd)

## 1. Soru

`score_fasta_kmer.py`, eğitim türü (Arabidopsis) dışında bir türe uygulandığında:

- **Sinyal varsa görebiliyor mu?** (duyarlılık / pozitif kontrol — V5)
- **Sinyal yokken sessiz kalıyor mu?** (özgüllük / negatif kontrol — V6)
- Bu davranış tek türe mi özgü, yoksa türler arasında tekrarlanıyor mu? (V7)

**Neden gerekli.** `results/validation/VALIDATION_REPORT.md` (3 Aralık) denetleyicinin Arabidopsis'te
bilerek eklenen kusurları yakaladığını gösteriyor (S0–S4, 30/30). Aynı raporun "Sınırlar" bölümü
şunu yazıyor: *"Tek tür (Arabidopsis) kullanıldı. Başka bir türe uygulama henüz yapılmadı."*
Bağımsız türlerde araç şu ana kadar yalnız "sinyal yok" sonucu üretti (mısır, monokot, ayçiçeği).
Hiç "sinyal var" demedi. Pozitif kontrolü olmayan bir araç, sonucu ne olursa olsun yorumlanamaz.

## 2. Yöntem

**Veri.** Ensembl Plants'ın kamuya açık ncRNA FASTA'ları. Laboratuvarın hiçbir verisi kullanılmaz.
Arka plan (normalizasyon için) aynı türün cDNA setinden alınan 2.000 dizilik örnek, tohum 0.

**Skorlayıcı.** `score_fasta_kmer.py`, `--train setA_ath`, varsayılan ayarlar. Dört model raporlanır:
len+GC RF, Dinük RF, 3-mer SVM, 3-mer RF. Etiket kullanılmaz (`--query-labels` verilmez), çünkü
hiçbir türde doğrulanmış fonksiyonel lncRNA etiketi yok.

**Ölçüt: Konum** = (çağrı oranı − FPR) / (Sens − FPR); 0 = eğitim negatifleri gibi çağrılıyor,
1 = eğitim pozitifleri gibi. Referans FPR ve Sens, Arabidopsis içi OOF skorlarından gelir.

**Birincil model: Dinük RF.** Hüküm yalnız buna göre verilir. Diğer üçü bilgi olarak raporlanır.
Gerekçe: len+GC bilerek kısayol modelidir, 3-mer'ler ara durumdadır; Dinük RF, kompozisyon ötesi
sinyali en doğrudan ölçen model olarak önceki raporlarda da birincil kullanıldı.

**Belirlenimcilik.** Her koşu `PYTHONHASHSEED=1` ve `=2` ile tekrarlanır; çıktılar birebir aynı
olmalıdır (Değişiklik 10 dersi).

## 3. V5 — Duyarlılık (pozitif kontrol)

`fx_common.planted_map` ile sorgu dizilerinin f oranına 10-mer motif yerleştirilir (tohum 11).
f ∈ {0,10; 0,25; 0,50}.

**Ölçüt (Değişiklik 11 dersi):** ham Konum değil, **artış**:

```
artış(f) = Konum(motifli, f) − Konum(motifsiz)
```

Aynı sorgu seti, aynı alt küme, aynı tohum; tek fark motif. Güven aralığı, dizi düzeyinde
eşleştirilmiş bootstrap (2000 tekrar) ile.

**Geçme kriteri:** en az bir f değerinde artışın alt %95 güven sınırı > 0.

**Kalırsa hüküm:** *"Araç bu türde kör — sentetik bir motifi bile göremiyor."* Bu durumda V6 ve V7
koşulur ama sonuçları "sinyal yok" diye yorumlanamaz, yalnız "ölçülemez" diye raporlanır.

## 4. V6 — Özgüllük (negatif kontrol)

`fx_common.shuffled_map` (dinükleotid-korumalı, Altschul–Erickson; tohum 7) ile sorgu dizileri
karıştırılır. Bileşim korunur, gerçek dizi düzeni yok olur.

**Ölçüt:** `fark = Konum(gerçek) − Konum(karıştırılmış)`, eşleştirilmiş bootstrap ile.

**Yorum kuralı (önceden sabit):**

| Sonuç | Anlamı |
|---|---|
| fark alt %95 GA > 0 | Araç o türde kompozisyon ötesi bir şey görüyor |
| fark güven aralığı 0'ı kapsıyor | Araç o türde yalnız bileşimi ölçüyor |

V6 bir geçme/kalma testi değildir; tanımlayıcıdır. Ayçiçeği için beklenen sonuç ikinci satırdır.

## 5. V7 — Tür paneli

**Panel (önceden sabit):** ayçiçeği (*Helianthus annuus*), pirinç (*Oryza sativa*), mısır (*Zea mays*),
domates (*Solanum lycopersicum*), biber (*Capsicum annuum*), soya (*Glycine max*), kavak (*Populus trichocarpa*).

Ensembl Plants'ta bir tür bulunamazsa ya da ncRNA seti 200 nt üstü 500 dizinin altındaysa, o tür
panelden çıkarılır ve raporda **adıyla ve gerekçesiyle** yazılır. Sessizce atlanmaz.

Her tür normalizasyonsuz ve `--normalize --query-bg <cDNA örneği>` ile iki kez skorlanır.

**Raporlanacak sütunlar:** tür, model, koşul (ham/normalize), Konum, çağrı oranı, eşlenmiş alt küme
çağrı oranı, GC Q1→Q4 gradyanı, eğitim setiyle örtüşen dizi sayısı, dizi sayısı, medyan uzunluk, ortalama GC.

**Önceden yazılan öngörü:** Panelin tamamında Dinük RF Konum'u 0,2'nin altında kalır ve GC gradyanı
her türde düşer (Q1 > Q4). Mısır ve domates için bu, `results/cross_species_results.csv`'deki mevcut
sayılarla tutarlı olmalıdır; tutarsızsa boru hattında bir fark var demektir ve önce o araştırılır.

## 6. Karar kuralı

| Durum | Hüküm |
|---|---|
| V5 kalır | Araç eğitim türü dışında kör. "Sinyal yok" sonuçları geri çekilir, yerine "ölçülemez" yazılır |
| V5 geçer, V6 farkı 0'ı kapsar, V7 öngörüyü doğrular | **Araç çalışıyor ve türler arası genelleme yok.** 3. bulgu bağımsız veriyle doğrulanmış olur |
| V5 geçer, V6 farkı > 0 bir türde | O türde kompozisyon ötesi sinyal var. Yeni ve beklenmedik bulgu; ayrıca incelenir |
| V7 tutarsız (bazı türlerde yüksek, bazılarında düşük) | Tür bağımlılığı var; hangi türün neyi paylaştığı araştırılır |

## 7. Bilinen sınırlar (koşudan önce yazıldı)

1. **Pozitif kontrol sentetiktir.** Yerleştirilmiş 10-mer motif, aracın *bileşim sinyali görme*
   yeteneğini sınar; biyolojik fonksiyonu değil. Geçmesi "araç fonksiyonel lncRNA bulur" demek değildir.
2. **Doğrulanmış etiket yok.** Hiçbir türde deneysel olarak doğrulanmış fonksiyonel lncRNA seti
   bulunmadığı için AUROC hesaplanamaz. Tüm ölçümler etiketsizdir.
3. **Biyotip sınırı.** Ensembl Plants'ta çoğu türde `lncRNA` biyotipi yoktur (ayçiçeğinde yok;
   hepsi genel `ncRNA`). İddia "ncRNA anotasyonu" düzeyinde kurulur. `lncRNA` biyotipi olan türlerde
   o alt küme ayrıca raporlanır.
4. **Uzunluk uyuşmazlığı.** Sorgu türlerinin medyan uzunluğu Arabidopsis pozitiflerinden (796 nt)
   belirgin biçimde farklı olabilir (ayçiçeği: 415 nt). Eşlenmiş alt küme bunu kısmen kontrol eder;
   her iki sayı da raporlanır.
5. **Mevcut kısayol açıklaması.** `VALIDATION_REPORT.md` Ek 1, gerçek kohorttaki 0,714 AUROC'un
   büyük kısmının bağlam/biyotip kısayoluyla açıklanabileceğini yazıyor. Türler arası sonuçlar
   bununla birlikte okunmalıdır.

## 8. Yeniden üretim

```bash
export PY=~/Desktop/EVlncRNA_net/EVLncRNA-net/venv/bin/python
$PY kill_tests/validation/v_crossspecies.py --fetch            # FASTA'ları indir
$PY kill_tests/validation/v_crossspecies.py --species helianthus --v5 --v6
$PY kill_tests/validation/v_crossspecies.py --panel            # V7
for h in 1 2; do PYTHONHASHSEED=$h $PY kill_tests/validation/v_crossspecies.py --species helianthus --v5; done
```
