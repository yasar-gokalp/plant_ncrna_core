# plant\_ncrna\_core – Öldürme Testi Protokolü

# plant\_ncrna\_core – Öldürme Testi Protokolü

Nov 27, 2026 · @yasar

## Kurallar ve karar kuralı

Rapor, Blok A–E'deki tüm **Z (zorunlu)** testler ön-kayıtlı kriterini geçtiğinde gönderilir. Kriterler test çalışmadan önce sabitlenir ve sonuç görüldükten sonra değiştirilmez.

- **Ön-kayıt:** Bu doküman, testler başlamadan repoya tarihli olarak eklenir (uygulamada: docs/kill\_test\_protocol.md, commit cf64271; planlanan ad ve tag şuydu: `docs/kill_tests_prereg.md` + git tag `prereg-2026-11`). Kriter değişirse eski hali silinmez, değişiklik gerekçesiyle yazılır.
- **Seviyeler:** Z = gönderimden önce zorunlu · Ö = önerilen, gönderimden önce yapılırsa iyi · S = sonra, rapora "sıradaki adım" olarak yazılır.
- **Ölümcül / daraltıcı:** Ölümcül kalma, ilgili iddiayı rapordan düşürür. Daraltıcı kalma, iddianın kapsamını küçültür (ör. "tüm türlerde" → "Arabidopsis içinde").
- **Sıra:** A → B → C → D → E → F. Bir blokta ölümcül kalma varsa, o iddiaya bağlı sonraki testler durur ve önce sebep bulunur.
- **Standart:** Her test ayrı betik, sabit tohum, `logs/` altında log, `results/` altında CSV. Güven aralıkları gen-grup bootstrap ile (2000 tekrar, %95).
- **Dürüstlük kuralı:** Kalan test raporda "kaldı" olarak yazılır, gizlenmez. Test, geçmesi için yeniden kurgulanmaz.

## Blok A – Altyapı ve tekrarlanabilirlik

Amacı: kodun her ortamda aynı sayıları verdiğini ve beklenmedik girdide sessizce yanlış sonuç üretmediğini göstermek. Doğruluğu sınamaz.

| # | Test | Nasıl | Geçme kriteri | Seviye |
| --- | --- | --- | --- | --- |
| A1 | Temiz klon | Taze klon + tüm veri hazırlığı, stabilite ve topluluk betikleri | `results/` ile maks. fark = 0 | Z – **GEÇTİ (27 Kasım)** |
| A2 | Yeni ortam | `requirements.lock`'tan sıfır venv, A1'i tekrarla | Maks. fark = 0 | Z |
| A3 | Determinizm | Aynı betik iki kez; `n_jobs=1` ve `n_jobs=-1` | Fark = 0 | Ö |
| A4 | Uç girdiler | N içeren, <200 nt, küçük harf, U içeren (RNA), boş, yinelenen ID'li FASTA | Çökmez; her durum için açık uyarı ya da hata; sessiz skor yok | Z |
| A5 | Skor tutarlılığı | Aynı diziyi farklı sırada ve farklı ID ile skorla | Skor birebir aynı (sıra ve ID bağımsız) | Z |
| A6 | Özellik doğruluğu | Elle hesaplanmış 3 kısa dizide dinükleotid/3-mer vektörü | Elle hesapla birebir; frekanslar toplamı = 1 | Z |

A4 ve A6, aracı başkası kullandığında en sık patlayan yerlerdir; ucuz oldukları için zorunlu.

**Değişiklik 1 (27 Kasım 2026, gerçek veride koşmadan önce):** A5 kriteri "skor birebir aynı (fark = 0)" → "maks. fark ≤ 1e-12". Gerekçe: sahte veriyle yapılan kod denemesinde tek dizi ve parti halinde skorlama arasında \~1e-16 kayan nokta farkı görüldü. Bu fark toplama sırasından gelir, skorun sıra/ID'den bağımsızlığıyla ilgili değildir. Ham farklar her çalıştırmada yazdırılır.

## Blok B – Sızıntı ve veri bütünlüğü

Amacı: test setinin eğitimde görülmemiş olduğunu ve etiketlerin doğru olduğunu kanıtlamak. EVlncRNA-net'i düşüren hata türü buydu; aynı ölçüyü kendi modelimize uyguluyoruz.

| # | Test | Nasıl | Geçme kriteri | Seviye |
| --- | --- | --- | --- | --- |
| B1 | Fold içi örtüşme | Her CV fold'unda train–test arası aynı AGI lokusu ve 12-mer containment ≥ 0,5 çiftleri | 0 lokus, 0 çift (her fold, her çekiliş) | Z – ölümcül |
| B2 | Paralog/homoloji | BLASTN (e ≤ 1e-5, kapsama ≥ %50) ile tüm pozitif+negatifleri kümele; küme bazlı GroupKFold ile topluluğu yeniden değerlendir | AUROC düşüşü ≤ 0,05 ve alt CI > 0,60 | Z – ölümcül |
| B3 | Sorgu setlerinde pozitif | RefSeq sorguları (4 tür) ile Set B pozitifleri arası 12-mer ≥ 0,5 | 0 eşleşme | Z |
| B4 | Negatif havuz kirliliği | 59 çözülmemiş EVLncRNAs kaydından en az isimli olanları (APOLO, ASCO, ELENA1 vb.) literatürden AGI'ye eşle, havuzda var mı bak, varsa çıkarıp topluluk testini tekrarla | Havuzda kalan 0; AUROC ve konum değişimi ≤ 0,02 | Ö |
| B5 | Etiket denetimi | 84 pozitiften rastgele 20'sinin EVLncRNAs kanıtını (deneysel yöntem, fenotip) elle kontrol et | ≥ 18/20 deneysel fonksiyon kanıtı taşıyor | Ö |
| B6 | Yinelenen dizi | Pozitif ve negatiflerde birebir aynı ya da birbirini kapsayan diziler | 0 | Z |

B2, önceki denetimde "kontrol edilmedi" diye yazdığımız en büyük açık sızıntı kaynağı.

## Blok C – Kısayol ve yalancı sinyal

Amacı: modelin "fonksiyonel lncRNA"yı mı, yoksa fonksiyonel olanlarla tesadüfen birlikte giden başka bir özelliği mi öğrendiğini ayırmak. EVlncRNA-net'e uyguladığımız testlerin aynısı kendi modelimize de uygulanır; adil karşılaştırma bunu gerektirir.

| # | Test | Nasıl | Geçme kriteri | Seviye |
| --- | --- | --- | --- | --- |
| C1 | Geniş kovaryat modeli | Yalnız dizi-dışı özelliklerle RF: kromozom, iplik, en yakın gene uzaklık, kodlayan genle örtüşme, TAIR10'da var mı (Araport11'de yeni mi), transkript biyotipi, izoform/ekzon sayısı | AUROC CI 0,5'i içerir; tek bir kovaryat ≥ 0,65 verirse kısayol adayı olarak C2–C3'te ayrıca incelenir | Z |
| C2 | Genomik bağlam | GFF'den her diziyi intergenik / antisense / intronik / örtüşen diye sınıfla; pozitif–negatif dağılımını karşılaştır (Fisher); AUROC'u yalnız intergenik alt kümede hesapla | İntergenik alt kümede alt CI > 0,5 ve tam setten düşüş ≤ 0,08 | Z – ölümcül |
| C3 | Kodlama benzerliği | En uzun ORF, Fickett skoru; model skoru ile Spearman; ORF uzunluğu eşleşmiş alt kümede AUROC | \|Spearman\| < 0,3 ve eşleşmiş alt kümede AUROC düşüşü ≤ 0,05 | Z |
| C4 | Topluluk permütasyon null | Etiketleri gen-grup içinde karıştır, tüm topluluk hattını 100 kez çalıştır | Gözlenen AUROC > null'un %99'u (p < 0,01); null ortalaması 0,50 ± 0,03 | Z |
| C5 | Kırpma testi (kendi modelimiz) | Tüm dizileri merkezden 200 nt'ye kırp, topluluğu değerlendir | AUROC düşüşü ≤ 0,10 (EVlncRNA-net 0,27 düşmüştü) | Z |
| C6 | Mononukleotid-koruyan karıştırma | Test dizilerini baz bileşimini koruyarak karıştır, yeniden skorla | AUROC ≥ 0,10 düşer (model GC'den fazlasını kullanıyor) | Ö |
| C7 | İfade düzeyi / araştırılma yanlılığı | Kamu ifade atlasından TPM; ifade eşleşmiş alt kümede AUROC | Düşüş ≤ 0,08 | S |

C1'deki "TAIR10'da var mı" sorusu önemli: pozitifler eski, iyi bilinen lokuslardan, negatifler yeni eklenmiş lokuslardan geliyorsa model anotasyon dönemini öğrenmiş olabilir. C2 ve C3, "fonksiyonel" yerine "kodlayan gene yakın" öğrenmiş olma riskini ölçer.

**Değişiklik 2 (27 Kasım 2026, gerçek veride koşmadan önce KABUL EDİLDİ; C3 için geçerli karar budur, özgün kriter bilgi için raporlanır):** C3'te "tüm diziler üzerinde |Spearman| < 0,3" yerine "sınıf içi |Spearman| < 0,3 (poz ve neg ayrı, ORF ve Fickett)" ve ORF-eşleşmiş alt kümeye ek olarak Fickett-eşleşmiş alt kümede de AUROC düşüşü ≤ 0,05. Gerekçe: tüm dizilerdeki korelasyon sınıf farkıyla karışır (yalnız etiketi bilen bir model de yüksek |ρ| verir) ve Fickett kendisi bir kompozisyon istatistiğidir. Betik iki kararı da ayrı satır olarak kaydeder; hangisinin geçerli olduğu gerçek sonuç görülmeden seçilmelidir. (Sahte veriyle kod denemesinde önerilen kriter de kaldı; öneri geçirmeye yönelik değildir.)

**Değişiklik 3 (27 Kasım 2026; C1 sonucu görüldükten sonra, C1b koşmadan önce):** C1 kaldı (dizi dışı kovaryat modeli AUROC 0,84). C1 metni kovaryat adayının "ayrıca incelenmesini" istiyor; bağlamı C2 inceliyor, biyotipi hiçbir test incelemiyordu. Bu yüzden **C1b** eklendi: Dinük RF için biyotip=ncRNA, biyotip=lncRNA ve intergenik ∩ ncRNA katmanlarının her birinde (en az 15 poz ve 15 neg varsa) AUROC alt %95 sınırı > 0,5 (en kötü toplulukta). Kriter C2 ile aynı mantıkta. Bu bir takip testidir: C1'in kalmasını geri almaz, yalnız kaymayı dizi modelinin kullanıp kullanmadığını ölçer. Ayrıca C3 kararının yuvarlanmış değerle verilmesi düzeltildi; karar artık ham değerle veriliyor.

**v2 tasarımı ve ön kayıtlı kriterleri (27 Kasım 2026, v2 hiç koşmadan önce):** C1 ve C1b kaldığı için negatifler yeniden eşleştirilir.

- **Eşleştirme kuralı:** Her pozitif için aday yalnız aynı *bağlam × biyotip* katmanından seçilir. Bağlam grupları: intergenik, antisense, genik (örtüşen + intronik); biyotip: Araport11 lncRNA / ncRNA. Katman içinde standartlaştırılmış 4 kovaryatta (uzunluk, GC, ekzon, izoform) en yakın 5 adaydan biri rastgele, iadesiz seçilir. Topluluk: 3 × 10 çekiliş, yeni tohumlar 7000 + 100e + i. Geri kalan her şey (CV, modeller, tür dışı skorlama) v1 ile aynıdır.
- **V2-1 Denge:** Her çekilişte katman eşleşmesi %100; kovaryat denge p değerleri raporlanır.
- **V2-1b Kovaryat kısayolu (Değişiklik 5; gerçek v2 koşmadan önce eklendi):** Yalnız 4 eşleştirme kovaryatıyla (uzunluk, GC, ekzon, izoform) kurulan RF, aynı topluluk CV'sinde AUROC %95 GA'sı 0,5'i içermeli (3/3). Gerekçe: katmanlı eşleştirme aday havuzunu daraltır (en dar katman: 62 pozitife 123 aday), bu yüzden kovaryat dengesi bozulabilir ve len+GC kısayolu geri gelebilir. Sahte veriyle yapılan kod denemesinde GC dengesi gerçekten bozuldu ve bu test onu yakaladı.
- **V2-2 Kovaryat kısayolu kapandı mı (C1, v2 negatifleriyle):** Dizi dışı kovaryat modelinin AUROC %95 GA'sı 0,5'i içerir (3/3 toplulukta). Kalırsa v2 de başarısız sayılır.
- **V2-3 Sinyal var mı:** Dinük RF topluluğunun AUROC alt %95 sınırı > 0,5 (id bazlı bootstrap, en kötü toplulukta). Kalırsa "eşleştirilmiş negatiflere karşı dizi sinyali gösterilemedi" raporlanır.
- **V2-4 Kalibrasyon (4. madde):** Dinük RF için domates ve biber konumu 3/3 toplulukta \[−0,3, +0,3\] içinde (v1 ile aynı kriter).
- **Testlerin tekrarı:** B1, B2, B3, B6, C1b, C2, C3, C4, C5 v2 negatifleriyle protokoldeki kriterleriyle yeniden koşturulur. Blok D ve E yalnız v2 üzerinde koşturulur.
- **Beklenti (dürüstlük notu):** C1b'ye göre v2 AUROC'unun yaklaşık 0,65 olması beklenir; bu durumda D1 kriteri (alt GA > 0,60) muhtemelen kalacaktır. Kriterler buna göre gevşetilmeyecektir.

## Blok D – Sağlamlık

Amacı: sonucun keyfi seçimlere (tohum, hiperparametre, eşleştirme ayarı, örneklem) bağlı olmadığını göstermek. Şu ana kadarki ± değerler yalnız çekiliş varyansını gösteriyor; pozitif örneklemin belirsizliğini içermiyor.

| # | Test | Nasıl | Geçme kriteri | Seviye |
| --- | --- | --- | --- | --- |
| D1 | Pozitif bootstrap CI | Topluluğun AUROC'u için gen-grup bootstrap (2000 tekrar) | Alt %95 sınır > 0,60 | Z |
| D2 | CV tohumu | 10 farklı CV tohumu | AUROC SS ≤ 0,03; konum kriteri ≥ 9/10 tohumda geçer | Z |
| D3 | Hiperparametre | RF: n\_estimators 100/500, max\_depth 4/8/sınırsız (6 kombinasyon) | AUROC değişimi ≤ 0,03; konum kriteri tüm kombinasyonlarda geçer | Ö |
| D4 | Eşleştirme ayarı | k = 3, 5, 10 en yakın komşu; denge testi her ayarda | Denge p > 0,05 ve konum kriteri her ayarda 3/3 | Ö |
| D5 | Öğrenme eğrisi | Pozitiflerin %50/%70/%90'ıyla 20'şer alt örnek | AUROC monoton artıyor ya da plato; %90'da tam setten fark ≤ 0,03 | Ö |
| D6 | Dizi gürültüsü | Test dizilerine %1 ve %5 rastgele mutasyon | Skor sıralaması Spearman ≥ 0,90 (%1), ≥ 0,70 (%5) | Ö |

D1'de alt sınır 0,60'ın altına inerse, "AUROC 0,76" yerine aralık raporlanır ve iddia "zayıf ama anlamlı sinyal"e daraltılır.

## Blok E – Türler arası doğruluk

Amacı: modelin başka türlerde yalnız iyi kalibre olmadığını, gerçekten fonksiyonel lncRNA'ları arka plandan ayırdığını göstermek. Şu anki "konum ≈ 0" sonucu bunu kanıtlamıyor: o türde hiçbir şey öğrenemeyen bir model de negatif gibi görünebilir.

EVLncRNAs 3.0 bitki tablosunda Arabidopsis dışı kullanılabilir kayıtlar: mısır 27 (20'sinde NCBI accession), domates 39 (5 accession + 4 koordinat), pirinç 45 (yalnız 4 accession). Diğer türlerde (Populus, Setaria, Manihot, buğday vb.) toplam \~150 kayıt daha var.

| # | Test | Nasıl | Geçme kriteri | Seviye |
| --- | --- | --- | --- | --- |
| E1 | Mısır pozitif kontrol | 20 accession'ı NCBI'dan çek; mısır RefSeq lnc\_1000 (GCF\_902167145.1) arka planına karşı, bilinenler arka plandan çıkarılarak, toplulukla skorla | AUROC alt %95 sınır > 0,50 | Z – ölümcül (türler arası ayırt etme iddiası için) |
| E2 | GC-eşleşmiş sıralama | E1'i, pozitiflerin GC dağılımına eşleştirilmiş arka planla tekrarla | Alt %95 sınır > 0,50 | Z – E1 ile birlikte |
| E3 | Domates + pirinç | Çözülebilen \~13 kaydı kendi türünün arka planında sırala; tanımlayıcı | Pozitiflerin medyan yüzdeliği > 60 | Ö |
| E4 | Çok türlü havuz | Accession'lı tüm Arabidopsis-dışı kayıtlar, her biri kendi türünün RefSeq lncRNA arka planına karşı yüzdelik; birleşik tek-örneklem Wilcoxon (H0: medyan = 50) | p < 0,01 ve medyan > 60 | Ö |
| E5 | Negatif kontrol dizileri | Aynı uzunluk dağılımında rastgele intergenik genomik dizi (transkript olmayan) | Çağrı oranı ≤ Arabidopsis içi FPR (0,38) | Ö |

E1 kalırsa kalibrasyon iddiası (konum ≈ 0) ayakta kalır ama rapora "türler arası ayırt etme gösterilemedi" yazılır ve biber için aday sıralaması önerisi geri çekilir. E2, E1'in GC kısayolundan geçmesini engeller.

Not: E1'in n'i 20 olduğu için CI geniş olacak (yaklaşık ±0,13). Bu yüzden kriter yalnız "0,5'ten iyi"; nokta tahmini iddia edilmez.

## Blok F – Bağımsız veriyle dış doğrulama

Amacı: modelin hiç görmediği ve seçimine bizim katılmadığımız bir veriyle **tek seferlik** test. A–E geçtikten sonra yapılır; analiz planı veri açılmadan kilitlenir.

**Veri adayı (öncelik sırasıyla):**

1. EVLncRNAs 3.0'dan sonra yayımlanmış, deneysel fonksiyonu gösterilmiş Arabidopsis lncRNA'ları (2025–2026 literatürü). Gerçek ileriye dönük test olur.
2. CRISPR/T-DNA mutant taramasında fenotip veren ve vermeyen lncRNA'lar (fenotip vermeyenler doğal negatif).
3. Solanaceae'de deneysel doğrulanmış lncRNA (hocalardan ya da literatürden).

**Kurallar:**

- [ ] Veriyi toplamadan önce kriterleri ve analiz betik adını bu bölüme yaz ve commit'le.
- [ ] Yeni pozitiflerin eğitim setiyle 12-mer ve BLASTN örtüşmesini kontrol et; örtüşenleri çıkar (sayısını raporla).
- [ ] Negatifleri aynı hatla (aynı kovaryat eşleştirmesi) üret.
- [ ] Mümkünse etiketleri biri kör kodlasın: skorlar etiketsiz üretilsin, etiket sonra açılsın.
- [ ] Tek çalıştırma. Sonuçtan sonra model, eşik ya da özellik değiştirilmez.
- [ ] Sonuç ne çıkarsa raporlanır.

**Geçme kriteri:** AUROC alt %95 sınır > 0,50; Arabidopsis-dışı veride konum |değer| ≤ 0,3. Pozitif sayısı < 15 ise yalnız tanımlayıcı raporlanır (medyan yüzdelik).

## Takip tablosu ve rapora etkisi

18 zorunlu testten 14'ü koşturuldu: 13 geçti (A4 ve B1 düzeltme sonrası, C3 eşikte), C1 kaldı. D1, D2, E1, E2, sınadıkları iddialar geri çekildiği için koşturulmadı. Ek testler: C1b kaldı; v2'de V2-1b ve V2-4 kaldı; IV kaldı (ayrıntılar aşağıda).

| Sıra | Test | Koruduğu iddia | Durum | Sonuç (sayı + CI) | Log / commit |
| --- | --- | --- | --- | --- | --- |
| 1 | A1 Temiz klon | Tekrarlanabilirlik | GEÇTİ | maks. fark 0 | v0.2.3 |
| 2 | A2 Yeni ortam | Tekrarlanabilirlik | GEÇTİ | maks. fark 0 (Python 3.12.3, taze venv) |  |
| 3 | A4 Uç girdiler | Araç kullanılabilirliği | GEÇTİ (düzeltme sonrası) | İlk koşu 3/10 KALDI (N'li dizi sessizce p=0,666; yinelenen ID sessiz kayıp; başlıksız dosyada KeyError). read\_fasta doğrulaması + ACGT-normalize kfreq sonrası 10/10. | 7a3a1a5 → f7f833a |
| 4 | A5 Skor tutarlılığı | Araç kullanılabilirliği | GEÇTİ | sıra+ID 0; tek tek ≤2,2e-16; CLI 0 (300 dizi) |  |
| 5 | A6 Özellik doğruluğu | Tüm sonuçlar | GEÇTİ | elle hesapla birebir; toplam = 1 |  |
| 6 | B1 Fold içi örtüşme | Topluluk AUROC | GEÇTİ (düzeltme sonrası) | İlk koşu KALDI: homolog pozitif çifti AT2G31585/AT5G48412 (12-mer 0,59) topluluk ve orig CV'de train–test arasında. Homolojiye duyarlı gruplama sonrası 3 şemada 0. Etki: topluluk dinük RF AUROC 0,760→0,763, biber konum +0,02→+0,04 (kriter 3/3 korunuyor); pair-aware dinük 0,729→0,735. | 7a3a1a5 → f7f833a |
| 7 | B3 Sorgu setlerinde pozitif | Türler arası konum | GEÇTİ | 4 türde 0 eşleşme (ilk koşuda betik hatası, düzeltildi) |  |
| 8 | B6 Yinelenen dizi | Topluluk AUROC | GEÇTİ | 410 dizide 0 birebir/alt dizi |  |
| 9 | B2 Paralog/homoloji | Topluluk AUROC | GEÇTİ | 6 BLAST homolog çift (1 poz-poz = B1 çifti, 5 poz-neg/neg-neg); homologlar eğitimden çıkarıldıktan sonra Dinük RF AUROC 0,763→0,762 (düşüş 0,001), alt GA 0,696. Doğrulama: boş homoloji listesiyle yayımlanan AUROC birebir. | cf868bd |
| 10 | C1 Geniş kovaryat | Topluluk öğrenilen sinyal | KALDI (daraltıcı) | Dizi dışı kovaryat modeli AUROC 0,838 / 0,849 / 0,847 (GA 0,5'i içermiyor). Kaynak: biyotip (poz %80 "ncRNA", neg %13; tek başına 0,83) ve bağlam (poz %79 intergenik, neg %38). Negatifler 4 kovaryatta eşleşmiş ama anotasyon sınıfı/bağlamda değil. Takip: C2 geçti (intergenik 0,71). C1b KALDI (298c501): aynı bağlam ve biyotip içinde (intergenik ∩ ncRNA, 62 poz / 39 neg) Dinük RF 0,658 / 0,635 / 0,649, alt GA 0,499 (kriter > 0,5). biyotip=ncRNA: 0,65–0,68 (alt GA 0,531); biyotip=lncRNA: 0,71–0,72 (alt GA 0,597, yalnız 17 poz). | dca2ab3 |
| 11 | C2 Genomik bağlam | Topluluk öğrenilen sinyal | GEÇTİ | Yalnız intergenik (66 poz / 135 neg): Dinük RF 0,714 / 0,718 / 0,710; düşüş 0,049; alt GA 0,621. Bağlam dağılımı farklı (Fisher p = 2e-11). | dca2ab3 |
| 12 | C3 Kodlama benzerliği | Topluluk öğrenilen sinyal | GEÇTİ (sınırda) | Sınıf içi maks \|ρ\| = 0,299912 (ham; kriter < 0,3 — eşiğin 0,0001 altında). Eşleşmiş düşüşler: ORF −0,033, Fickett +0,019. Özgün kriter (bilgi): 0,20. | 298c501 |
| 13 | C4 Permütasyon null | Topluluk AUROC | GEÇTİ | Gözlenen 0,770; null 0,499 ± 0,041 (%99: 0,575); p = 0,0099 (n = 100) | dca2ab3 |
| 14 | C5 Kırpma testi | Adil karşılaştırma | GEÇTİ | Dinük RF 0,763 → (a) yalnız test kırpık 0,682 \[düşüş 0,081\], (b) eğitim+test 0,688 \[0,075\]. EVlncRNA-net (a): 0,27 düşüş. | dca2ab3 |
| 15 | D1 Pozitif bootstrap | Topluluk AUROC | Koşturulmadı (iddia geri çekildi) |  |  |
| 16 | D2 CV tohumu | Topluluk konum | Koşturulmadı (iddia geri çekildi) |  |  |
| 17 | E1 Mısır pozitif kontrol | Biber sıralama önerisi | Koşturulmadı (öneri geri çekildi) |  |  |
| 18 | E2 GC-eşleşmiş sıralama | Biber sıralama önerisi | Koşturulmadı (öneri geri çekildi) |  |  |

**v2 sonuçları (225c350, 27 Kasım 2026):**

| Kriter / test | Sonuç | Sayı |
| --- | --- | --- |
| V2-1 Katman eşleşmesi | GEÇTİ | %100; ama uzunluk dengesi bozuk (p ort 0,01, min 0,00), izoform p min 0,01 |
| V2-1b Kovaryat kısayolu | KALDI | 4 kovaryat RF 0,677 / 0,687 / 0,663 (GA alt sınır 0,59–0,62) |
| V2-2 (C1 v2) | GEÇTİ | dizi dışı kovaryat 0,537 / 0,509 / 0,488 |
| V2-3 Sinyal | GEÇTİ (V2-1b nedeniyle yorumlanamaz) | Dinük RF 0,685 / 0,679 / 0,688; alt GA 0,606 — 4 kovaryat modeliyle aynı düzeyde |
| V2-4 Kalibrasyon | KALDI | domates −4,22 / −2,28 / −2,78; biber −4,09 / −2,07 / −2,53 (Ath içi FPR 0,72) |
| C1b v2 | KALDI | lncRNA katmanı (17 poz) alt GA 0,496; ncRNA 0,597; intergenik ∩ ncRNA 0,579 |
| C2 v2 | GEÇTİ | intergenik 0,68; düşüş 0,007 |
| C3 v2 | KALDI | sınıf içi maks |
| C5 v2 | GEÇTİ (eşikte) | düşüş (a) 0,100 / (b) 0,074 |
| B1 / B6 v2 | KALDI | havuzda bir lokus diğerinin alt dizisi (AT2G22482.1 ⊂ AT2G07585.1) |
| B2, B3, C4 v2 | GEÇTİ | B2 düşüş −0,003; C4 p = 0,0099 |

Yorum: Katman eşleştirmesi anotasyon kısayolunu kapattı (C1 0,84 → 0,51), ama en kalabalık pozitif katmanında (intergenik ncRNA: 62 pozitife 123 aday) uzunluğu dengeleyemedi; uzunluk kısayolu geri geldi ve dizi modeli kovaryat modeliyle aynı AUROC'u veriyor. V2-4'teki büyük negatif konumlar, küçük havuzda çekilişler arası örtüşme yüzünden CV eğitiminin dengesizleşmesiyle (Ath içi FPR 0,72) uyumlu; kriter yine de kaldı.

**IV — Artımlı değer testi (Değişiklik 6; v2 sonuçlarından sonra, IV koşmadan önce sabitlendi):** Soru: dizi kompozisyonu, bilinen tüm karıştırıcıların üstüne bilgi ekliyor mu? v1 çekilişleri (3 × 10, tohum 5000+; B1/B6 geçmiş, 4 kovaryat dengeli) ve yayımlanan fold'lar kullanılır. Model A: uzunluk, GC, ekzon, izoform, bağlam (intergenik / antisense / genik), biyotip (ncRNA), en yakın protein kodlayan gene log uzaklık. Model B: A + dinükleotid (16). İkisi de aynı RF (n = 100, derinlik 4, tohum 42), aynı topluluk CV'si. **Kriter:** ΔAUROC = B − A için eşleştirilmiş id bazlı bootstrap (2000) %95 GA alt sınırı > 0, 3/3 toplulukta. Geçerse: "dizi kompozisyonu, anotasyon sınıfı, bağlam ve 4 kovaryatın üstüne bilgi ekliyor" denebilir. Kalırsa: "bilinen karıştırıcıların üstüne dizi sinyali gösterilemedi". 3-mer RF ile aynı karşılaştırma bilgi için raporlanır.

**IV sonucu (2efd129): KALDI.** Model A (yalnız karıştırıcılar) 0,845 / 0,857 / 0,855; Model B (A + dinükleotid) 0,863 / 0,867 / 0,869; Δ +0,018 / +0,010 / +0,014, %95 GA alt sınırları −0,021 / −0,024 / −0,023. 3-mer ile Δ −0,009 ile +0,005 arası. Sonuç: bilinen karıştırıcıların üstüne dizi kompozisyonu sinyali gösterilemedi; üst GA sınırlarına göre dizi en fazla yaklaşık +0,05 AUROC ekliyor olabilir. Ayrıca yalnız anotasyon ve kovaryatlardan oluşan Model A, eşleştirilmiş negatiflere karşı 0,85 AUROC veriyor.

**Nihai durum (27 Kasım 2026):** 4. madde (eşleştirilmiş negatiflerle dizi sinyali + kalibrasyon) ve biber aday sıralaması önerisi geri çekildi. Blok D (sıra 15–16) ve Blok E (sıra 17–18) yalnız bu iki iddiayı sınıyordu; iddialar geri çekildiği için koşturulmadı. 1–3. maddeler bu protokolden etkilenmedi. Yeni bulgu (C1, C1b, v2, IV): her negatif tanımında eşleştirilmeyen özellik bir kısayola dönüşüyor (eşleştirilmemiş: uzunluk/GC; 4 kovaryat eşleşmiş: anotasyon sınıfı/bağlam; bağlam×biyotip eşleşmiş: uzunluk).

**Mail iddialarına etkisi (protokol başındaki plan, tarihçe için korunuyor; güncel durum yukarıdaki "Nihai durum" paragrafında):**

- **1–3. maddeler** (EVlncRNA-net sızıntısı, kısayol, kalibrasyon bozulması) zaten doğrulandı; bu protokolden etkilenmez. Yalnız C5, kendi modelimize aynı testi uygulamadığımız itirazını kapatır.
- **4. madde** (topluluk kaymayı gideriyor) B1, B2, C1–C5, D1, D2'ye bağlı. Biri ölümcül kalırsa madde daraltılır ya da çıkar.
- **"Biber transkriptomunda aday sıralaması"** önerisi E1 ve E2'ye bağlı. Kalırsa öneri geri çekilir, yerine "önce türler arası doğruluk" adımı yazılır.

**Tahmini süre:** 1–8 (ucuz kontroller) bir akşam · 9–12 bir akşam · 13–16 bir akşam (permütasyon uzun sürer, arka planda) · 17–18 bir akşam. Toplam yaklaşık 4 çalışma akşamı. (Gerçekleşen: A1–C5, C1b, v2 ve IV tek akşamda, 27 Kasım 18:30–20:50.)
