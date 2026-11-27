plant_ncrna_core – Öldürme Testi Protokolü
Nov 27, 2026 · @yasar
Kurallar ve karar kuralı
Rapor, Blok A–E'deki tüm Z (zorunlu) testler ön-kayıtlı kriterini geçtiğinde gönderilir. Kriterler test çalışmadan önce sabitlenir ve sonuç görüldükten sonra değiştirilmez.
• Ön-kayıt: Bu doküman, testler başlamadan repoya tarihli olarak eklenir (docs/kill_tests_prereg.md + git tag prereg-2026-11). Kriter değişirse eski hali silinmez, değişiklik gerekçesiyle yazılır.
• Seviyeler: Z = gönderimden önce zorunlu · Ö = önerilen, gönderimden önce yapılırsa iyi · S = sonra, rapora "sıradaki adım" olarak yazılır.
• Ölümcül / daraltıcı: Ölümcül kalma, ilgili iddiayı rapordan düşürür. Daraltıcı kalma, iddianın kapsamını küçültür (ör. "tüm türlerde" → "Arabidopsis içinde").
• Sıra: A → B → C → D → E → F. Bir blokta ölümcül kalma varsa, o iddiaya bağlı sonraki testler durur ve önce sebep bulunur.
• Standart: Her test ayrı betik, sabit tohum, logs/ altında log, results/ altında CSV. Güven aralıkları gen-grup bootstrap ile (2000 tekrar, %95).
• Dürüstlük kuralı: Kalan test raporda "kaldı" olarak yazılır, gizlenmez. Test, geçmesi için yeniden kurgulanmaz.
Blok A – Altyapı ve tekrarlanabilirlik
Amacı: kodun her ortamda aynı sayıları verdiğini ve beklenmedik girdide sessizce yanlış sonuç üretmediğini göstermek. Doğruluğu sınamaz.
#
Test
Nasıl
Geçme kriteri
Seviye
A1
Temiz klon
Taze klon + tüm veri hazırlığı, stabilite ve topluluk betikleri
results/ ile maks. fark = 0
Z – GEÇTİ (27 Kasım)
A2
Yeni ortam
requirements.lock'tan sıfır venv, A1'i tekrarla
Maks. fark = 0
Z
A3
Determinizm
Aynı betik iki kez; n_jobs=1 ve n_jobs=-1
Fark = 0
Ö
A4
Uç girdiler
N içeren, <200 nt, küçük harf, U içeren (RNA), boş, yinelenen ID'li FASTA
Çökmez; her durum için açık uyarı ya da hata; sessiz skor yok
Z
A5
Skor tutarlılığı
Aynı diziyi farklı sırada ve farklı ID ile skorla
Skor birebir aynı (sıra ve ID bağımsız)
Z
A6
Özellik doğruluğu
Elle hesaplanmış 3 kısa dizide dinükleotid/3-mer vektörü
Elle hesapla birebir; frekanslar toplamı = 1
Z
A4 ve A6, aracı başkası kullandığında en sık patlayan yerlerdir; ucuz oldukları için zorunlu.
Blok B – Sızıntı ve veri bütünlüğü
Amacı: test setinin eğitimde görülmemiş olduğunu ve etiketlerin doğru olduğunu kanıtlamak. EVlncRNA-net'i düşüren hata türü buydu; aynı ölçüyü kendi modelimize uyguluyoruz.
#
Test
Nasıl
Geçme kriteri
Seviye
B1
Fold içi örtüşme
Her CV fold'unda train–test arası aynı AGI lokusu ve 12-mer containment ≥ 0,5 çiftleri
0 lokus, 0 çift (her fold, her çekiliş)
Z – ölümcül
B2
Paralog/homoloji
BLASTN (e ≤ 1e-5, kapsama ≥ %50) ile tüm pozitif+negatifleri kümele; küme bazlı GroupKFold ile topluluğu yeniden değerlendir
AUROC düşüşü ≤ 0,05 ve alt CI > 0,60
Z – ölümcül
B3
Sorgu setlerinde pozitif
RefSeq sorguları (4 tür) ile Set B pozitifleri arası 12-mer ≥ 0,5
0 eşleşme
Z
B4
Negatif havuz kirliliği
59 çözülmemiş EVLncRNAs kaydından en az isimli olanları (APOLO, ASCO, ELENA1 vb.) literatürden AGI'ye eşle, havuzda var mı bak, varsa çıkarıp topluluk testini tekrarla
Havuzda kalan 0; AUROC ve konum değişimi ≤ 0,02
Ö
B5
Etiket denetimi
84 pozitiften rastgele 20'sinin EVLncRNAs kanıtını (deneysel yöntem, fenotip) elle kontrol et
≥ 18/20 deneysel fonksiyon kanıtı taşıyor
Ö
B6
Yinelenen dizi
Pozitif ve negatiflerde birebir aynı ya da birbirini kapsayan diziler
0
Z
B2, önceki denetimde "kontrol edilmedi" diye yazdığımız en büyük açık sızıntı kaynağı.
Blok C – Kısayol ve yalancı sinyal
Amacı: modelin "fonksiyonel lncRNA"yı mı, yoksa fonksiyonel olanlarla tesadüfen birlikte giden başka bir özelliği mi öğrendiğini ayırmak. EVlncRNA-net'e uyguladığımız testlerin aynısı kendi modelimize de uygulanır; adil karşılaştırma bunu gerektirir.
#
Test
Nasıl
Geçme kriteri
Seviye
C1
Geniş kovaryat modeli
Yalnız dizi-dışı özelliklerle RF: kromozom, iplik, en yakın gene uzaklık, kodlayan genle örtüşme, TAIR10'da var mı (Araport11'de yeni mi), transkript biyotipi, izoform/ekzon sayısı
AUROC CI 0,5'i içerir; tek bir kovaryat ≥ 0,65 verirse kısayol adayı olarak C2–C3'te ayrıca incelenir
Z
C2
Genomik bağlam
GFF'den her diziyi intergenik / antisense / intronik / örtüşen diye sınıfla; pozitif–negatif dağılımını karşılaştır (Fisher); AUROC'u yalnız intergenik alt kümede hesapla
İntergenik alt kümede alt CI > 0,5 ve tam setten düşüş ≤ 0,08
Z – ölümcül
C3
Kodlama benzerliği
En uzun ORF, Fickett skoru; model skoru ile Spearman; ORF uzunluğu eşleşmiş alt kümede AUROC
|Spearman| < 0,3 ve eşleşmiş alt kümede AUROC düşüşü ≤ 0,05
Z
C4
Topluluk permütasyon null
Etiketleri gen-grup içinde karıştır, tüm topluluk hattını 100 kez çalıştır
Gözlenen AUROC > null'un %99'u (p < 0,01); null ortalaması 0,50 ± 0,03
Z
C5
Kırpma testi (kendi modelimiz)
Tüm dizileri merkezden 200 nt'ye kırp, topluluğu değerlendir
AUROC düşüşü ≤ 0,10 (EVlncRNA-net 0,27 düşmüştü)
Z
C6
Mononukleotid-koruyan karıştırma
Test dizilerini baz bileşimini koruyarak karıştır, yeniden skorla
AUROC ≥ 0,10 düşer (model GC'den fazlasını kullanıyor)
Ö
C7
İfade düzeyi / araştırılma yanlılığı
Kamu ifade atlasından TPM; ifade eşleşmiş alt kümede AUROC
Düşüş ≤ 0,08
S
C1'deki "TAIR10'da var mı" sorusu önemli: pozitifler eski, iyi bilinen lokuslardan, negatifler yeni eklenmiş lokuslardan geliyorsa model anotasyon dönemini öğrenmiş olabilir. C2 ve C3, "fonksiyonel" yerine "kodlayan gene yakın" öğrenmiş olma riskini ölçer.
Blok D – Sağlamlık
Amacı: sonucun keyfi seçimlere (tohum, hiperparametre, eşleştirme ayarı, örneklem) bağlı olmadığını göstermek. Şu ana kadarki ± değerler yalnız çekiliş varyansını gösteriyor; pozitif örneklemin belirsizliğini içermiyor.
#
Test
Nasıl
Geçme kriteri
Seviye
D1
Pozitif bootstrap CI
Topluluğun AUROC'u için gen-grup bootstrap (2000 tekrar)
Alt %95 sınır > 0,60
Z
D2
CV tohumu
10 farklı CV tohumu
AUROC SS ≤ 0,03; konum kriteri ≥ 9/10 tohumda geçer
Z
D3
Hiperparametre
RF: n_estimators 100/500, max_depth 4/8/sınırsız (6 kombinasyon)
AUROC değişimi ≤ 0,03; konum kriteri tüm kombinasyonlarda geçer
Ö
D4
Eşleştirme ayarı
k = 3, 5, 10 en yakın komşu; denge testi her ayarda
Denge p > 0,05 ve konum kriteri her ayarda 3/3
Ö
D5
Öğrenme eğrisi
Pozitiflerin %50/%70/%90'ıyla 20'şer alt örnek
AUROC monoton artıyor ya da plato; %90'da tam setten fark ≤ 0,03
Ö
D6
Dizi gürültüsü
Test dizilerine %1 ve %5 rastgele mutasyon
Skor sıralaması Spearman ≥ 0,90 (%1), ≥ 0,70 (%5)
Ö
D1'de alt sınır 0,60'ın altına inerse, "AUROC 0,76" yerine aralık raporlanır ve iddia "zayıf ama anlamlı sinyal"e daraltılır.
Blok E – Türler arası doğruluk
Amacı: modelin başka türlerde yalnız iyi kalibre olmadığını, gerçekten fonksiyonel lncRNA'ları arka plandan ayırdığını göstermek. Şu anki "konum ≈ 0" sonucu bunu kanıtlamıyor: o türde hiçbir şey öğrenemeyen bir model de negatif gibi görünebilir.
EVLncRNAs 3.0 bitki tablosunda Arabidopsis dışı kullanılabilir kayıtlar: mısır 27 (20'sinde NCBI accession), domates 39 (5 accession + 4 koordinat), pirinç 45 (yalnız 4 accession). Diğer türlerde (Populus, Setaria, Manihot, buğday vb.) toplam ~150 kayıt daha var.
#
Test
Nasıl
Geçme kriteri
Seviye
E1
Mısır pozitif kontrol
20 accession'ı NCBI'dan çek; mısır RefSeq lnc_1000 (GCF_902167145.1) arka planına karşı, bilinenler arka plandan çıkarılarak, toplulukla skorla
AUROC alt %95 sınır > 0,50
Z – ölümcül (türler arası ayırt etme iddiası için)
E2
GC-eşleşmiş sıralama
E1'i, pozitiflerin GC dağılımına eşleştirilmiş arka planla tekrarla
Alt %95 sınır > 0,50
Z – E1 ile birlikte
E3
Domates + pirinç
Çözülebilen ~13 kaydı kendi türünün arka planında sırala; tanımlayıcı
Pozitiflerin medyan yüzdeliği > 60
Ö
E4
Çok türlü havuz
Accession'lı tüm Arabidopsis-dışı kayıtlar, her biri kendi türünün RefSeq lncRNA arka planına karşı yüzdelik; birleşik tek-örneklem Wilcoxon (H0: medyan = 50)
p < 0,01 ve medyan > 60
Ö
E5
Negatif kontrol dizileri
Aynı uzunluk dağılımında rastgele intergenik genomik dizi (transkript olmayan)
Çağrı oranı ≤ Arabidopsis içi FPR (0,38)
Ö
E1 kalırsa kalibrasyon iddiası (konum ≈ 0) ayakta kalır ama rapora "türler arası ayırt etme gösterilemedi" yazılır ve biber için aday sıralaması önerisi geri çekilir. E2, E1'in GC kısayolundan geçmesini engeller.
Not: E1'in n'i 20 olduğu için CI geniş olacak (yaklaşık ±0,13). Bu yüzden kriter yalnız "0,5'ten iyi"; nokta tahmini iddia edilmez.
Blok F – Bağımsız veriyle dış doğrulama
Amacı: modelin hiç görmediği ve seçimine bizim katılmadığımız bir veriyle tek seferlik test. A–E geçtikten sonra yapılır; analiz planı veri açılmadan kilitlenir.
Veri adayı (öncelik sırasıyla):
1.  EVLncRNAs 3.0'dan sonra yayımlanmış, deneysel fonksiyonu gösterilmiş Arabidopsis lncRNA'ları (2025–2026 literatürü). Gerçek ileriye dönük test olur.
2.  CRISPR/T-DNA mutant taramasında fenotip veren ve vermeyen lncRNA'lar (fenotip vermeyenler doğal negatif).
3.  Solanaceae'de deneysel doğrulanmış lncRNA (hocalardan ya da literatürden).
Kurallar:
[ ] Veriyi toplamadan önce kriterleri ve analiz betik adını bu bölüme yaz ve commit'le.
[ ] Yeni pozitiflerin eğitim setiyle 12-mer ve BLASTN örtüşmesini kontrol et; örtüşenleri çıkar (sayısını raporla).
[ ] Negatifleri aynı hatla (aynı kovaryat eşleştirmesi) üret.
[ ] Mümkünse etiketleri biri kör kodlasın: skorlar etiketsiz üretilsin, etiket sonra açılsın.
[ ] Tek çalıştırma. Sonuçtan sonra model, eşik ya da özellik değiştirilmez.
[ ] Sonuç ne çıkarsa raporlanır.
Geçme kriteri: AUROC alt %95 sınır > 0,50; Arabidopsis-dışı veride konum |değer| ≤ 0,3. Pozitif sayısı < 15 ise yalnız tanımlayıcı raporlanır (medyan yüzdelik).
Takip tablosu ve rapora etkisi
18 zorunlu test var (A1 geçti, 17 kaldı); çalıştırma sırası ucuzdan pahalıya. Her test bitince Durum ve Sonuç sütunlarını doldur.
Sıra
Test
Koruduğu iddia
Durum
Sonuç (sayı + CI)
Log / commit
1
A1 Temiz klon
Tekrarlanabilirlik
GEÇTİ
maks. fark 0
v0.2.3
2
A2 Yeni ortam
Tekrarlanabilirlik
Bekliyor


3
A4 Uç girdiler
Araç kullanılabilirliği
Bekliyor


4
A5 Skor tutarlılığı
Araç kullanılabilirliği
Bekliyor


5
A6 Özellik doğruluğu
Tüm sonuçlar
Bekliyor


6
B1 Fold içi örtüşme
Topluluk AUROC
Bekliyor


7
B3 Sorgu setlerinde pozitif
Türler arası konum
Bekliyor


8
B6 Yinelenen dizi
Topluluk AUROC
Bekliyor


9
B2 Paralog/homoloji
Topluluk AUROC
Bekliyor


10
C1 Geniş kovaryat
Topluluk öğrenilen sinyal
Bekliyor


11
C2 Genomik bağlam
Topluluk öğrenilen sinyal
Bekliyor


12
C3 Kodlama benzerliği
Topluluk öğrenilen sinyal
Bekliyor


13
C4 Permütasyon null
Topluluk AUROC
Bekliyor


14
C5 Kırpma testi
Adil karşılaştırma
Bekliyor


15
D1 Pozitif bootstrap
Topluluk AUROC
Bekliyor


16
D2 CV tohumu
Topluluk konum
Bekliyor


17
E1 Mısır pozitif kontrol
Biber sıralama önerisi
Bekliyor


18
E2 GC-eşleşmiş sıralama
Biber sıralama önerisi
Bekliyor


Mail iddialarına etkisi:
• 1–3. maddeler (EVlncRNA-net sızıntısı, kısayol, kalibrasyon bozulması) zaten doğrulandı; bu protokolden etkilenmez. Yalnız C5, kendi modelimize aynı testi uygulamadığımız itirazını kapatır.
• 4. madde (topluluk kaymayı gideriyor) B1, B2, C1–C5, D1, D2'ye bağlı. Biri ölümcül kalırsa madde daraltılır ya da çıkar.
• "Biber transkriptomunda aday sıralaması" önerisi E1 ve E2'ye bağlı. Kalırsa öneri geri çekilir, yerine "önce türler arası doğruluk" adımı yazılır.
Tahmini süre: 1–8 (ucuz kontroller) bir akşam · 9–12 bir akşam · 13–16 bir akşam (permütasyon uzun sürer, arka planda) · 17–18 bir akşam. Toplam yaklaşık 4 çalışma akşamı.
