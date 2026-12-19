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

---

## Değişiklik 12 (19 Aralık 2026, 01:00 — V5/V6/V7'nin HİÇBİRİ KOŞULMADAN ÖNCE)

**Durumun kaydı.** Bu değişiklik, ön-kayıt commit'lendikten (`d9460db`) sonra ama V5, V6 veya V7'nin
hiçbir koşusu yapılmadan önce yazıldı. Hiçbir türler-arası sonuç görülmedi; değişiklik bir sonuca
bakılarak yapılmıyor. Yukarıdaki 3. bölüm ve 6. bölümün V5 satırı **silinmedi**; bu değişiklik
onların yerine geçer ve ikisi de karşılaştırma için yerinde bırakıldı.

**Gerekçe.** `score_fasta_kmer.py` küresel dinükleotid/3-mer frekansı ölçer; lokal bir motifi
yalnızca kompozisyonu kaydırdığı ölçüde "görür". Dolayısıyla 3. bölümdeki geçme/kalma kriteri
("en az bir f'de artışın alt %95 GA > 0") aracın kör olup olmadığını değil, yerleştirilen motifin
kompozisyonu tesadüfen yeterince kaydırıp kaydırmadığını sınıyordu. Ölçek ölçülmeden bu kriterin
"kalması" yorumlanamaz.

**Ölçüm.** `kill_tests/validation/v_motif_scale.py` (commit `d9460db` ile koşuldu),
çıktı `results/validation/v_motif_scale.csv` ve `v_motif_scale.md`. Birim: her özellik için
|fark| / sınıf-içi birleşik SS; üç ölçüm de aynı paydaya (Ath Set A: 128 poz, 282 neg) bölünür.
Birincil uzay **Dinük(16)**; 3-mer(64) CSV'de.

| ölçüm | ortalama | en büyük | en çok kayan özellik |
|---|---|---|---|
| A — sınıf etkisi, eşleştirilmemiş negatif (128 vs 282) | 0,308 SD | 0,874 SD | TT |
| **A2 — sınıf etkisi, eşleştirilmiş negatif, E0 (84 vs 291)** | **0,355 SD** | 0,866 SD | AC |
| C — tür etkisi, Ath poz vs ayçiçeği (128 vs 5297) | 0,412 SD | 0,934 SD | TT |

Motif dozu (aynı 124 pozitif, medyan 824 nt, motif `AATCGGGACA`, tohum 11):

| kopya | kapsam | ortalama | A2'nin katı |
|---|---|---|---|
| 1 | %1,2 | 0,050 SD | 0,14× |
| 2 | %2,4 | 0,101 SD | 0,28× |
| 4 | %4,9 | 0,200 SD | 0,56× |
| 8 | %9,7 | 0,399 SD | 1,12× |
| 16 | %19,4 | 0,815 SD | 2,30× |

Kayma kopya sayısında doğrusaldır (kopya ×2 → kayma ×2, beş noktada da).

**Birincil referans çizgi: A2 = 0,355 SD.** Gerekçe: aracın görmesi beklenen şey, uzunluk/GC/bağlam
karıştırıcıları dengelendikten sonra kalan kompozisyon farkıdır; eşleştirme Tool 1'in kendi
negatif tanımıdır. A (0,308 SD) ikincil olarak raporlanır; ikisi arasındaki fark %15'tir, bu yüzden
hangisinin seçildiği hükmü değiştirmez. Önceden yazılan öngörü: eşleştirmenin sınıf farkını
*küçülteceği* bekleniyordu; ölçüm bunun tersini verdi (0,308 → 0,355) ve bu bekleyiş yanlıştı.

**Yeni V5 tasarımı (3. bölümün yerine).** V5 artık bir geçme/kalma testi değil, bir
**kalibrasyon eğrisidir**. Her koşulda iki şey ölçülür:
(a) koşulun kompozisyonda yarattığı kayma (SD, yukarıdaki birimde),
(b) artış = Konum(koşul) − Konum(taban), aynı sorgu seti ve aynı tohumla, eşleştirilmiş
bootstrap (2000) ile; taban çizgiye göre ölçüm kuralı (Değişiklik 11) aynen geçerlidir.

- **V5a — doz-yanıt:** kopya ∈ {1, 2, 4, 8, 16} × f ∈ {0,10; 0,25; 0,50}, `fx_common.planted_map`,
  tohum 11. Not: `planted_map`'in `copies` varsayılanı 2'dir; her koşuda açıkça geçilir.
- **V5b — kompozisyon spike'ı:** sorgu dizilerinin f kadarı, dinükleotid-karıştırılmış
  (`fx_common.shuffled_map`, Altschul–Erickson, tohum 7) Arabidopsis pozitifleriyle değiştirilir.
  Uzunluk sorgu dizisine ±%15 içinde eşlenir (`score_fasta_kmer.matched_mask` ile aynı tolerans);
  tolerans içinde Ath pozitifi bulunamayan sorgu dizisi değiştirilmez ve **sayısı raporlanır**.
  Karıştırma dizi kimliğini yok eder, kompozisyonu korur → sızıntı ya da homoloji olmaz.
  V5b dinükleotid frekansını birebir koruduğu için **Dinük RF'in (birincil model) temiz pozitif
  kontrolüdür**; 3-mer frekansını korumaz, bu yüzden 3-mer modelleri için yalnız yaklaşıktır.

**Raporlanacak asıl sayı: TESPİT EDİLEN EN KÜÇÜK KAYMA** — artışın alt %95 GA'sının 0'ı aştığı
en düşük kaymanın SD değeri. Referans çizgi 0,355 SD; eşik bu çizginin altında kalırsa araç
gerçekçi büyüklükteki bir sınıf farkını görebiliyor demektir, üstünde kalırsa göremiyor demektir.

**6. bölümün V5 satırının yerine geçen hüküm.** "V5 kalır → araç kör" satırı geçersizdir.
Yerine: tespit edilen en küçük kayma raporlanır ve referans çizgiyle oranlanır. Hiçbir koşulda
artış tespit edilemezse hüküm "araç bu türde 0,815 SD'ye (en yüksek denenen doz) kadar kör"
olur — koşulsuz "kör" değil. V6 ve V7 her durumda koşulur; V5'in eşiği referans çizginin
üstündeyse onların "sinyal yok" sonuçları "ölçülemez" diye raporlanır.

**7. bölüme eklenen 6. sınır — pozitif kontrol yanlış yöne itiyor.** Yerleştirilen motifin en çok
kaydırdığı özellik GG'dir (motif `AATCGGGACA`, GG iki kez); gerçek sınıf farkının en çok kaydırdığı
özellik eşleştirilmemiş karşılaştırmada TT, eşleştirilmişte AC'dir. Yani V5a, büyüklük eşitlense
bile kompozisyon uzayında sınıf farkından **başka bir eksende** sınama yapar; duyarlılığı yöne
bağlıysa V5a onu yakalamaz. V5b bu sınırı giderir, çünkü enjekte edilen kompozisyon doğrudan
Arabidopsis pozitiflerinindir. Bu nedenle V5b, V5a'nın tamamlayıcısıdır, alternatifi değil.

**Bu değişiklikle geri çekilen sayılar.** 18–19 Aralık gecesi kodu kaydedilmemiş bir çalıştırmada
üretilen şu altı sayı geri çekilmiştir ve bir daha kullanılmayacaktır: tek 10-mer kopyasının
kaymasi 0,099 SD (en büyük 0,202 SD); Arabidopsis pozitif–negatif gerçek farkı 0,083 SD
(en büyük 0,220 SD); doz tablosu 1/4/8/16 kopya → 0,099 / 0,331 / 0,594 / 1,042 SD; Arabidopsis
pozitifleri ile ayçiçeği arasındaki fark 0,329 SD ve "tür etkisi sınıf etkisinin ~4 katı" yorumu.
Gerekçe: `v_motif_scale.py` ile yeniden üretilmiyorlar. Kapsam yüzdeleri (%2,5 / %10,1 / %20,2 /
%40,3) o çalıştırmadaki kopya etiketlerinin gerçek dozun yarısı olduğunu gösteriyor; etiket
düzeltildikten sonra bile yalnız en düşük doz tutuyor (0,099 ↔ 0,101), 8 ve 16 kopyada değerler
%17–27 düşük ve eğri alt-doğrusal, oysa ölçülen eğri doğrusal. Tür/sınıf oranı ~4 kat değil,
**1,2 kattır** (0,412 / 0,355).

---

## Değişiklik 13 (19 Aralık 2026, 01:15 — V5/V6/V7'nin HİÇBİRİ KOŞULMADAN ÖNCE)

**Durumun kaydı.** V5, V6 ve V7'nin hiçbir gerçek koşusu yapılmadı. Yalnız `--smoke` ile bir duman
testi koşuldu (tek tür, 300 dizi, kopya {1,16}, f {0,50}, bootstrap 200, normalize kapalı); çıktısı
`results/validation/crossspecies_*_smoke.csv` içinde `smoke=True` ile ayrı tutulur, rapora girmez ve
**hiçbir ölçütün belirlenmesinde kullanılmadı**. Bu değişiklik, duman testinin ortaya çıkardığı üç
yapısal sorunu kapatır; hiçbir eşiği sonuca bakarak değiştirmez. Değişiklik 12 ve yukarıdaki
3.–7. bölümler silinmedi.

### Madde 1 — V5a: yerleştirme yuvası sınırı

`fx_common.planted_map` kopyaları `motif_len*2` adımlı yuvalara yerleştirir; bu nedenle 16 kopya
yaklaşık 311 nt'den kısa bir diziye sığmaz ve `numpy` hata verir. Sorgu türlerinin medyan uzunluğu
Arabidopsis pozitiflerinden kısadır (ön-kayıt §7 madde 4), yani bu bir kenar durum değildir.

**Kural:** hedef yerleştirme sayısı `round(f × N)` olarak korunur, ancak yerleştirme yalnız o kopya
sayısı için yeterli yuvası olan dizilere yapılır. Her satırda `f_hedef`, `f_gerçekleşen` ve
`yuvası_yetmeyen` raporlanır. Gerçekleşen doz hedeften sapabilir; yorum `f_gerçekleşen` üzerinden
yapılır. Sessizce atlanan dizi yoktur.

### Madde 2 — V5b: kaynak pozitifin kırpılması ve bağımsız karıştırma

3. bölümün ve Değişiklik 12'nin V5b tanımı (`shuffled_map`, tohum 7, uzunluk ±%15 eşleme) iki
sorun üretir: (a) Arabidopsis'te yalnız 128 pozitif vardır, f = 0,50'de binlerce ikame gerekir ve
aynı karıştırılmış dizi defalarca yerine konarak sorgu setine **birebir yinelenen diziler** sokar;
(b) tolerans dışında kalan sorgu dizileri hiç ikame edilmez.

**Kural:** her ikame için kaynak Arabidopsis pozitifi `fx_common.dinuc_shuffle` ile **bağımsız**
karıştırılır (tohum 7'den türetilmiş, ikame sırasına göre belirlenimci) ve sorgu dizisinin
uzunluğuna **kırpılır**. Kaynak, hedeften uzun olanlar arasından döngüsel ve belirlenimci seçilir.
Kırpma uzunluk eşleme ihtiyacını kaldırır; bağımsız karıştırma yinelenmeyi kaldırır.
±%15 tolerans kuralı bu maddeyle yürürlükten kalkar.

**Sınır:** tam dinükleotid karıştırma dinükleotid frekansını birebir korur; kırpılmış bir önek
kompozisyonu yalnız **yaklaşık** korur (örnekleme gürültüsü kadar). V5b artık tam değil yaklaşık
bir kompozisyon spike'ıdır. Raporlanan sütunlar: `f_gerçekleşen`, `kırpılamayan` (her Ath
pozitifinden uzun sorgu dizileri), `farklı_kaynak_pozitifi`, `yinelenen_kopya`.

### Madde 3 — V6'nın kapsamı: birincil model için tanım gereği sıfır

Dinükleotid-korumalı karıştırma (Altschul–Erickson), tanımı gereği dizinin dinükleotid sayımlarını
ve dolayısıyla GC'sini ve uzunluğunu **birebir** korur. `Dinük RF` yalnız dinükleotid frekans
vektörünü, `len+GC RF` yalnız uzunluk ve GC'yi görür. Bu iki model için gerçek ve karıştırılmış
dizinin girdisi özdeştir; V6 farkı ölçüm sonucu değil, bir özdeşliktir ve sıfırdır.

**Kural:** V6 yalnız `3-mer SVM` ve `3-mer RF` için yorumlanır (3-mer frekansı karıştırmayla
korunmaz). `Dinük RF` ve `len+GC RF` satırları hesaplanıp yazılır ama `yorumlanır = False` ile
işaretlenir ve hükme girmez. 4. bölümdeki yorum tablosu bu iki model için geçersizdir.
Bu özdeşlik her koşuda `crossspecies_v6_raw.csv`'nin `kayma_ort_SD` sütununda kayda geçer
(Dinük uzayında tam olarak 0).

**Sonuç:** V6'nın "araç o türde kompozisyon ötesi bir şey görüyor mu" sorusu, birincil model olan
Dinük RF için **sorulamaz**. Bu soruyu yalnız 3-mer modelleri yanıtlayabilir. Ön-kayıt §4'ün
"V6 bir geçme/kalma testi değildir; tanımlayıcıdır" ifadesi geçerliliğini korur.

### Madde 4 — işaretli büyüklüğün ayrıca raporlanması (hüküm değişmez)

V5'in geçme ölçütü, Değişiklik 12'de yazıldığı gibi **tek yönlü** kalır: artışın alt %95 güven
sınırı > 0. Bu kural değiştirilmemiştir. Buna ek olarak her satırda `artış_mutlak` ve `işaret`
sütunları raporlanır, böylece doza bağlı ama negatif yönlü bir tepki kayıtta görünür ve
"tespit yok" ile "tepki yok" birbirinden ayırt edilebilir. Bu bir ölçüt değişikliği değil,
raporlama eklemesidir; hüküm yalnız `tespit` sütununa göre verilir.

### Madde 5 — V6: 4. bölümün yorum tablosu eksik

4. bölümün tablosu iki durum tanımlar: `fark` alt %95 GA > 0, ve GA sıfırı kapsıyor. Üçüncü bir
durum mümkündür ve tabloda yoktur: **farkın güven aralığının tamamı sıfırın altında** olması, yani
aracın dinükleotid-karıştırılmış dizileri gerçeklerden daha sık "fonksiyonel" çağırması. Duman
testinde bu durum görüldü (normalize kolunda `3-mer SVM`); duman testi sonuç değildir ve hiçbir
eşiği belirlememiştir, ama tablonun eksikliğini gerçek koşudan önce ortaya çıkardı.

**Kural (tabloya eklenen üçüncü satır):**

| Sonuç | Anlamı |
|---|---|
| fark GA'sının tamamı < 0 | Araç o türde gerçek dizi düzenini "daha az fonksiyonel" olarak çağırıyor; kompozisyon ötesi yapı çağrı oranını DÜŞÜRÜYOR |

Bu satır, 1. satırın simetrik tamamlayıcısıdır: eşiği veriye bakarak seçilmemiştir, yalnız zaten
var olan kuralın işaret bakımından aynadaki halidir. 4. bölümün "V6 bir geçme/kalma testi değildir;
tanımlayıcıdır" ifadesi geçerliliğini korur, dolayısıyla bu ekleme **hiçbir hükmü değiştirmez**.

**V5 ile farkı, bilerek:** Değişiklik 13 madde 4'te V5'in tek yönlü geçme ölçütü korunmuştu, çünkü
orası bir *hüküm* kuralıdır ve duman testinde negatif işaret görüldükten sonra iki yönlüye çevirmek
sonuca bakıp ölçüt gevşetmek olurdu. V6'da ise hüküm yoktur; eklenen şey yalnız betimleyici bir
tablonun eksik satırıdır. İki durumun farklı ele alınması bu ayrımdandır.

### Ek kayıt

- `--smoke` ve gerçek koşu, `.crossspecies_state.json` içinde aynı etiketleri kullanıyordu; gerçek
  koşu duman testinde yapılmış koşulları sessizce atlardı. Etiketler `smoke|` önekiyle ayrıldı.
- Panel verisi Ensembl Plants **release-63**'ten indirilmiştir; tür, URL, dosya adı, bayt ve SHA256
  `results/validation/PROVENANCE.csv`'de kayıtlıdır. Ayçiçeği derlemesi `HanXRQr2.0-SUNRISE`, yani
  daha önceki ayçiçeği koşularıyla aynı derlemedir.
- Ön-kayıt §2 arka plan setine uzunluk sınırı koymaz; sorgu setine konan `>= 200 nt` filtresi arka
  plana uygulanmaz. Arka plandaki 200 nt altı dizi sayısı her koşuda ekrana yazılır.

### Düzeltme — Değişiklik 12'deki commit atfı yanlıştı

Değişiklik 12, ölçümün "`kill_tests/validation/v_motif_scale.py` (commit `d9460db` ile koşuldu)"
olduğunu yazıyor ve `results/validation/v_motif_scale.csv` her satırda `commit = d9460db` taşıyor.
**Bu atıf yanlıştır:** betik koştuğu sırada henüz hiç commit'lenmemişti; `d9460db` onu içermez.
Kodu `dbaf006` ile commit'lendi. Ölçülen sayılar değişmiyor, yalnız hangi commit'in o kodu
içerdiği düzeliyor: **ölçümün kodu `dbaf006`'dadır.** Değişiklik 12'nin metni silinmedi.

Sebep bir koddaki eksiklikti, insan hatası değil: damga `git diff --quiet HEAD -- '*.py'` ile
hesaplanıyordu; bu komut yalnız **izlenen** dosyalardaki değişikliği görür, hiç izlenmeyen bir
dosyayı görmez. Yeni bir betiğin ilk koşusu her zaman bu durumdadır, yani delik en çok tam da
yeni ölçüm kodunda açıktı. Aynı mantık `kill_tests/_common.py`'nin `record()` fonksiyonundaydı,
dolayısıyla `results/kill_tests/summary.csv`'deki damgalar da aynı deliği taşıyor.

**Düzeltme:** damga tek kaynağa alındı (`_common.git_stamp`) ve izlenmeyen `.py` dosyası varsa
`-untracked` son eki eklenir (`.gitignore`'daki dosyalar hariç). `tests/test_git_stamp.py`
düzeltmeyi kırmızı-yeşil olarak kanıtlar: `test_untracked_py_is_flagged` düzeltmeden önce kalır.
Bu değişiklik hiçbir ölçütü ve hiçbir ölçülen değeri etkilemez; yalnız sonuçların hangi koda ait
olduğunu doğru yazar.
