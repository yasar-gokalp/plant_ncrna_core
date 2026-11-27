# Savunma notları

Sunumda ya da hakem sürecinde gelebilecek itirazlar ve cevapları. Her cevap ölçülmüş bir sayıya ve
dosyaya dayanır. İddiaların tam listesi: [`CLAIMS.md`](CLAIMS.md). Protokol: [`kill_test_protocol.md`](kill_test_protocol.md).

---

## A. Tasarım ve veri

**1. "84 pozitif çok az değil mi?"**
Evet, az. Bu yüzden her sayıyı güven aralığıyla veriyoruz ve "gösterilemedi" ile "yok" arasındaki farkı
koruyoruz. Arabidopsis'te deneysel fonksiyonu olan, AGI'ye bağlanabilen ve diğer setlerle sızıntı
yapmayan lncRNA sayısı bu kadar. Küçük örneklem bir sınırlılık, ama bulgularımızı (sızıntı, kısayol)
zayıflatmıyor; tersine, küçük setlerde kısayolların ne kadar kolay "başarı" ürettiğini gösteriyor.

**2. "Negatiflerin bir kısmı aslında fonksiyonel olabilir."**
Doğru, etiket gürültüsü var. Önlemler: Set B pozitif lokusları, Set A pozitifleriyle örtüşen lokuslar,
EVLncRNAs 3.0'daki tüm AGI lokusları ve 178 EVLncRNAs dizisi (12-mer) havuzdan çıkarıldı. Kalan risk:
AGI'si ve accession'ı olmayan 59 kayıt. Etiket gürültüsü ayrım gücünü düşürür, yükseltmez; yani
bulduğumuz kısayollar gürültüyle açıklanamaz.

**3. "Neden EVlncRNA-net'i kendi setleriyle değil, yeniden bölerek değerlendirdin?"**
İkisini de yaptık. Yayımlanan test setinde en az 11/32 test pozitifi eğitimde aynı genin başka
izoformlarıyla yer alıyor. Sızan 8 pozitifin (12-mer tanımı) 8'i de doğru tahmin ediliyor, temizlerde bu
oran 15/24. Ama dürüst olmak gerekirse: sızanlar çıkarılınca AUROC 0,920'den 0,895'e iniyor ve güven
aralıkları örtüşüyor, yani mevcut test setinde AUROC düşüşünü gösteremiyoruz; düşüş duyarlılıkta
(0,72 → 0,63) ve MCC'de (0,66 → 0,58). Gen düzeyinde baştan bölüp yeniden eğitince 0,849 çıkıyor, ama bu
farklı bir test seti, doğrudan 0,920 ile karşılaştırılmamalı.

**3b. "Sızıntı var ama AUROC düşmüyorsa ne önemi var?"**
Üç nedenle önemli: (1) sızan pozitiflerin hepsi doğru tahmin ediliyor, yani model bu örneklerde ezberden
yararlanıyor; (2) test seti çok küçük (32 pozitif), AUROC farkını gösterecek güç yok, yokluğu kanıtlanmış
değil; (3) asıl büyük etki negatif tanımından geliyor (bulgu 2): uzunluk + GC tek başına 0,81–0,86.

**4. "Önce '0/32 sızıntı' demiştin, sonra 11/32 oldu. Hangisi doğru?"**
11/32. İlk sayı cd-hit-est-2d'nin varsayılan `-s2` ayarı yüzünden yanlıştı: bu ayar, uzunlukları çok
farklı dizileri karşılaştırmadan eliyordu, kısa izoformlar kaçıyordu. GeneID ve 12-mer containment ile
iki bağımsız yoldan ölçünce sızıntı ortaya çıktı. Hatayı kendimiz bulduk ve kayıt altında.

**5. "Neden bu kadar basit modeller (RF, derinlik 4)?"**
Amaç en iyi modeli kurmak değil, bir sinyalin var olup olmadığını ve neye dayandığını sınamaktı. Kısayol
problemi model karmaşıklığından bağımsız: derin bir model olan EVlncRNA-net de aynı uzunluk/GC kısayolunu
kullanıyor (kırpma testinde 0,864 → 0,591). Karmaşık model kısayolu daha iyi öğrenir, ortadan kaldırmaz.

## B. Kısayollar ve eşleştirme

**6. "Uzunluk ve GC farkı biyolojik olarak anlamlı olamaz mı?"**
Olabilir. Ama o zaman model "fonksiyonel lncRNA"yı değil, "uzun ve belli GC'deki transkripti" öğrenmiş
olur. Kanıt: kırpma testinde EVlncRNA-net'in başarısı büyük ölçüde gidiyor (0,27 düşüş) ve türler arasında
kalibrasyon bozuluyor (biber konum 0,92, pirinç −0,41). Dikkat: türler arası kaymayı yalnız GC'ye
bağlamıyoruz; uzunluk/GC eşlenmiş alt kümede de sürüyor. Tür içinde ise hata GC çeyrekleriyle açıkça
değişiyor (biberde çağrı oranı 0,84 → 0,17).

**7. "Anotasyon modeli 0,85 veriyorsa, belki anotasyon özellikleri gerçekten fonksiyonu yansıtıyor?"**
Kısmen yansıtıyor olabilir: fonksiyonel lncRNA'ların daha çok intergenik olması biyolojik olabilir.
(Not: "intergenik" bizim tanımımızda "kodlayan genle örtüşmeyen" demek; intergenik pozitiflerin %76'sı bir
kodlayan gene 1 kb'den yakın, yani çoğu gen-komşusu lokus.)
Ama en güçlü özellik biyotip ("ncRNA" ve "lncRNA" ayrımı, tek başına 0,83) ve bu büyük ölçüde anotasyon
tarihini yansıtıyor: pozitifler çoğunlukla eski TAIR döneminde tanımlanmış, iyi çalışılmış lokuslar.
Bu da "hangi lncRNA'ların çalışılıp fonksiyon etiketi aldığı" sorusunda bir seçilim yanlılığına işaret
ediyor. Bu veriyle biyolojiyi seçilimden ayıramıyoruz; bunu açıkça sınırlılık olarak yazıyoruz.

**8. "Neden negatifleri daha iyi eşleştirmedin (v2)?"**
Denedik. Bağlam × biyotip katmanında birebir eşleştirme anotasyon kısayolunu kapattı (C1 0,84 → 0,51).
Ama pozitiflerin %74'ü (62/84) intergenik ncRNA katmanında, havuzda bu katmandan yalnız 123 lokus var ve
uzunlukları pozitiflerden farklı. Uzunluk dengelenemedi (p ≈ 0,00) ve uzunluk kısayolu geri geldi. Bu,
Araport11'in mevcut anotasyonunun bir sınırı: tüm özelliklerde aynı anda eşleşmiş negatif seti bu havuzla
kurulamıyor. Bu yüzden eşleştirmeyi bırakıp artımlı değer testine (IV) geçtik.

**9. "IV kaldı. Yani dizi işe yaramıyor mu?"**
Hayır, bunu söylemiyoruz. Söylediğimiz: bilinen karıştırıcılar modele verildiğinde, dinükleotidi
eklemek AUROC'u +0,01–0,02 artırıyor ve güven aralığı 0'ı içeriyor. Üst sınıra göre dizi en fazla ~0,05
ekliyor olabilir. 84 pozitifle bundan küçük bir etkiyi gösterecek gücümüz yok. Bu "yokluk kanıtı" değil,
"bu veriyle gösterilemedi".

## C. Yöntem ve dürüstlük

**10. "Kriterleri sonuçlara bakıp değiştirdin mi?"**
Protokol testlerden önce commit'lendi (cf64271). Altı değişiklik var, hepsi gerekçesiyle belgede ve hepsi
ilgili test gerçek veride koşmadan önce yapıldı:
1. A5 toleransı (kayan nokta, ~1e-16),
2. C3'te sınıf içi korelasyon (sınıf farkıyla karışmasın diye; sahte veride önerilen kriter de kalmıştı),
3. C1b takip testinin eklenmesi (C1 kaldıktan sonra, C1b koşmadan önce),
4. v2 tasarımı ve kriterleri (v2 koşmadan önce),
5. V2-1b'nin eklenmesi (v2 koşmadan önce; sahte veride görülen risk üzerine),
6. IV testi (v2'den sonra, IV koşmadan önce).

Hiçbir kriter bir testi geçirmek için gevşetilmedi. Kalan testler raporda "kaldı" olarak duruyor:
C1, C1b, V2-1b, V2-4, IV.

**11. "C3 0,2999 ile geçti, bu geçmek sayılır mı?"**
Kurala göre geçti, ama raporda "eşikte" diye yazıyoruz. Asıl kanıt eşleştirilmiş alt kümeler: ORF
uzunluğu ve Fickett skoruna göre eşleştirince AUROC değişmiyor (−0,033 / +0,019). Model kodlama
potansiyeli üzerinden ayırt etmiyor.

**12. "Permütasyon p-değeri neden tam 0,0099?"**
100 permütasyonla ulaşılabilecek en küçük değer bu: (1 + 0) / (1 + 100). Hiçbir permütasyon gözlenen
AUROC'a (0,770) ulaşmadı; null ortalaması 0,499 ± 0,041.

**13. "Konum metriği nedir, neden diğer türlerde AUROC vermiyorsun?"**
Diğer türlerde etiketli fonksiyonel lncRNA yok, bu yüzden AUROC hesaplanamaz. Konum, modelin o türün
lncRNA'larını Arabidopsis negatifleri gibi mi (0) yoksa pozitifleri gibi mi (1) çağırdığını gösterir:
(çağrı oranı − FPR) / (duyarlılık − FPR). Doğruluk değil kalibrasyon ölçer. Kendi topluluğumuzda bu metrik
CV eğitimindeki dengesizliğe duyarlı çıktı (v2'de FPR 0,72 olunca konum −2 ile −4 arası); bunu da
sınırlılık olarak not ettik.

**14. "Sonuçlar tekrarlanabilir mi?"**
Evet. Taze klon ve sıfırdan veri hazırlığıyla sonuçlar birebir aynı (A1, maks. fark 0);
`requirements.lock`'tan kurulan yeni ortamda da aynı (A2). Tüm rastgelelik tohumlu, her adım commit'li,
her test logu repoda.

**15. "Topluluk 0,76, anotasyon modeli 0,85. EVlncRNA-net de 0,849. Yani anotasyon modeli EVlncRNA-net
kadar iyi mi?"**
Bunu iddia etmiyoruz: sayılar farklı test setlerinde ölçüldü (Set B eşleştirilmiş negatifler ile Set A gen
düzeyi). Aynı modeli Set A'nın Arabidopsis kısmında denemek doğal bir sonraki adım.

## D. Bundan sonrası

**16. "Peki bu bir araç mı?"**
Şu haliyle hayır: fonksiyonel lncRNA tahmin eden bir araç sunmuyoruz. Elimizde olan: (1) bitki lncRNA
benchmark'ları için tekrarlanabilir bir denetim hattı, (2) önceden kayıtlı, otomatik çalışan bir öldürme
testi takımı, (3) üç bağımsız negatif tasarımında kısayolların nasıl yer değiştirdiğini gösteren bir bulgu.

**17. "Biber için ne öneriyorsun?"**
Bir aday sıralaması önermiyoruz: bilinen karıştırıcıların üstüne dizi sinyali gösterilemedi ve türler arası
kalibrasyon güvenilir değil. Biber için önce deneysel olarak doğrulanmış pozitifler gerekli (protokol Blok F);
laboratuvarın üreteceği veri burada belirleyici olur.

**18. "Sonraki somut adımlar?"**
- Anotasyon modelini Set A'nın Arabidopsis kısmında gen düzeyinde değerlendirmek (EVlncRNA-net ile aynı test seti).
- 59 çözülmemiş EVLncRNAs kaydını literatürden AGI'ye eşlemek.
- EVLncRNAs 3.0 sonrası yayımlanmış Arabidopsis lncRNA'larıyla ileriye dönük dış doğrulama (Blok F).
- Bulguları kısa bir benchmark notu olarak yazmak.
