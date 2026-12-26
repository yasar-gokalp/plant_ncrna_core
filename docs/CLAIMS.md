# İddia defteri (nihai, 27 Kasım 2026)

Her iddia için: ne söylüyoruz, hangi kanıta dayanıyor, kanıtın düzeyi, sınırlılığı. Bu belge yalnız
ölçülmüş sonuçları içerir; her sayı bir betiğe, bir sonuç dosyasına ve bir commit'e bağlıdır.
Öldürme testi protokolü ve tüm kriterler: [`docs/kill_test_protocol.md`](kill_test_protocol.md).
Savunma notları (beklenen itirazlar ve cevapları): [`docs/DEFENSE_NOTES.md`](DEFENSE_NOTES.md).

## Özet

| # | İddia | Durum |
|---|---|---|
| 1 | EVlncRNA-net'in bitki test setinde gen düzeyinde sızıntı var; sızan genlerin hepsi doğru tahmin ediliyor; AUROC düşüşü mevcut test setinde gösterilemiyor, düşüş duyarlılık ve MCC'de | **Ayakta** |
| 2 | Eşleştirilmemiş negatiflerde uzunluk + GC tek başına yüksek AUROC veriyor (kısayol); EVlncRNA-net bu kısayola dayanıyor | **Ayakta** |
| 3 | Arabidopsis'te eğitilen modeller başka türlerde yanlış kalibre oluyor; tür içinde hata GC ile ilişkili | **Ayakta** |
| 4 | Eşleştirilmiş negatiflerle kurulan topluluk, dizi sinyalini koruyup tür kaymasını gideriyor | **Geri çekildi** |
| 5 | Eşleştirmediğin özellik kısayola dönüşüyor: her negatif tanımı bir kısayol açıyor | **Yeni, ayakta** |
| 6 | Bilinen karıştırıcıların üstüne dizi kompozisyonu sinyali bu veriyle gösterilemiyor | **Yeni, ayakta (yokluk kanıtı değil)** |
| — | Biber transkriptomunda aday lncRNA sıralaması önerisi | **Geri çekildi** |
| — | 4 katmanlı filtre mimarisi, 241/189 ve 38 aday sayıları, %95,2 korunma | **Geri çekildi** (repoda kodu yok) |

---

## 1. EVlncRNA-net gen düzeyi sızıntısı — AYAKTA

- **İddia:** Yayımlanmış bitki test setinde test pozitiflerinin bir kısmı eğitimde aynı genin başka
  izoformlarıyla yer alıyor ve bu pozitiflerin hepsi doğru tahmin ediliyor. Ancak mevcut test setinde
  AUROC düşüşü istatistiksel olarak gösterilemiyor; düşüş duyarlılık ve MCC'de.
- **Kanıt** (`evlncrnanet_audit/evlncrna_net_audit_evidence.txt`):

  | | Değer |
  |---|---|
  | Yayımlanan bitki modeli, orijinal test (n = 96) | AUROC 0,920 [0,861–0,967]; duyarlılık 0,72 (23/32); MCC 0,66 |
  | Sızan pozitif | GeneID ile en az 11/32; 12-mer containment ≥ 0,5 ile 8/32 (8'i de GeneID'li 11'in içinde) |
  | Sızan pozitiflerde başarı | 8/8 doğru; temiz pozitiflerde 15/24 (%62,5); tek yönlü hipergeometrik p = 0,047 (post hoc) |
  | Sızıntısız test (n = 88) | AUROC 0,895 [0,822–0,954] (GA örtüşüyor); duyarlılık 0,63; MCC 0,58 |
  | Gen düzeyinde yeniden bölüp eğitince (farklı test seti) | AUROC 0,849; 3-mer SVM'e karşı eşleştirilmiş Δ +0,064 [+0,026, +0,107] |

  - Önceki "0/32" sonucu geçersizdi: cd-hit-est-2d'nin varsayılan `-s2` ayarı uzunluğu çok farklı dizileri
    karşılaştırmadan eliyordu.
  - Betikler: `evlncrnanet_audit/` (sızıntı: `leakage_kmer.py`, `test_locus_audit.py`, `full_locus_check.py`;
    gen düzeyinde yeniden eğitim: `retrain_plant_group_cv.py`); Set A gen grupları: `build_set_A_groups.py`.
- **Düzey:** Doğrudan ölçüm; sızıntı iki bağımsız tanımla (GeneID, 12-mer) doğrulandı.
- **Sınırlılık:** Test seti küçük (32 pozitif) ve %90'ı Arabidopsis; AUROC farkını gösterecek güç yok.
  8/8 bulgusu post hoc. EVlncRNA-net tek tohumla yeniden eğitildi.

## 2. Negatif tanımı kısayolu (eşleştirilmemiş negatifler) — AYAKTA

- **İddia:** Aynı 84 pozitife karşı, eşleştirilmemiş negatiflerde yalnız uzunluk + GC yüksek AUROC veriyor;
  eşleştirilmiş negatiflerde (N1) bu kısayol yok.
- **Kanıt** (`run_negative_covariate_controls.py`, `results/negative_covariate_controls_results.csv`,
  `logs/negcov_v2.log`; B1 düzeltmesinden sonra yeniden koşturuldu, değişmedi):

  | Negatif tanımı | len + GC AUROC |
  |---|---|
  | N1 — 4 kovaryatta eşleştirilmiş Araport11 ncRNA | 0,465 (v0.2.3'te 0,479; fark 75 → 74 CV grubundan) |
  | N2a — Ensembl yüksek verimli lncRNA | 0,814 |
  | N2b — mRNA | 0,857 |

  - N1'de EVlncRNA-net ile dinükleotid RF arasında fark saptanmadı: Δ = +0,012 [−0,053, +0,076]
    (`kill_tests/audit/run_n1_paired.py`, `results/audit/n1_evlncrnanet/run.log`, 74 grup, birleşik grup bootstrap'ı).
  - Kırpma testi: N2a'da eğitilmiş EVlncRNA-net, test dizileri merkezden 200 nt'ye kırpılınca 0,864 → 0,591.
    Aynı test kendi modelimize uygulandı (C5): 0,763 → 0,682, yani düşüş 0,08 (EVlncRNA-net'te 0,27).
- **Düzey:** Ön kayıtlı kontroller + kırpma ile nedensel test.
- **Sınırlılık:** N1 Δ için 26 Aralık 2026'ya kadar burada −0,009 [−0,068, +0,051] yazıyordu; o sayının
  kaynak dosyası kayıptır (`AUDIT_2026-11-30.md` O1) ve yeniden üretilen değerle değiştirildi. İki aralık da
  sıfırı kapsar; bu, farkın olmadığını değil, bu veriyle gösterilemediğini söyler. Ayrıca N1'in kendisi anotasyon sınıfında
  eşleşmemiştir (bkz. iddia 5): "N1'de kısayol yok" ifadesi yalnız uzunluk/GC için geçerlidir.

## 3. Türler arası kalibrasyon bozulması — AYAKTA

- **İddia:** Arabidopsis'te (Set A, eşleştirilmemiş negatifler) eğitilen modeller düşük GC'li türlerde
  (domates, biber) fazla, yüksek GC'li pirinçte az "fonksiyonel" çağırıyor.
- **Kanıt** (`score_fasta_kmer.py`, `logs/score_*_v2.log`; A4 düzeltmesinden sonra yeniden koşturuldu,
  birebir aynı). 3-mer SVM, konum (0 = Ath negatifleri gibi, 1 = Ath pozitifleri gibi çağrılıyor):

  | Sorgu (RefSeq lncRNA, 1000) | Ort. GC | Konum |
  |---|---|---|
  | Arabidopsis (kontrol) | 0,393 | −0,09 |
  | Domates | 0,356 | 0,85 |
  | Biber | 0,368 | 0,92 |
  | Pirinç | 0,492 | −0,41 |

  - Tür içi GC gradyanı: biberde çağrı oranı GC Q1 → Q4: 0,84 → 0,17.
  - Tür arka planına göre z-normalizasyon denendi ve reddedildi (kalibrasyonu düzeltmedi).
- **Düzey:** Dört türde tutarlı yön; Arabidopsis kontrolü beklenen yerde.
- **Sınırlılık:** Diğer türlerde etiket yok; konum doğruluk değil kalibrasyon ölçer. Sorgular tek
  kaynaktan (RefSeq Gnomon modelleri). GC tek açıklama değil: uzunluğu ve GC'si Ath pozitiflerine
  eşlenmiş sorgu alt kümesinde de aşırı çağrı sürüyor (3-mer SVM, biber 0,57 → 0,52; domates 0,54 → 0,52).
  Ath RefSeq kontrolü diğer türlerin sorgularından kısa (medyan 342 nt; domates 949, biber 1322, pirinç 1000),
  yani birebir karşılaştırılabilir bir kontrol değil.

## 4. Eşleştirilmiş negatif topluluğu — GERİ ÇEKİLDİ

- **Eski iddia:** 10 çekilişlik dinükleotid RF topluluğu Ath içi AUROC 0,76 ile dizi sinyalini taşıyor ve
  domates/biber/pirinç konumunu ±0,3 içine çekiyor.
- **Neden geri çekildi** (öldürme testleri, `results/kill_tests/summary.csv`):
  - **C1 (KALDI):** Hiç dizi kullanmayan kovaryat modeli (bağlam, biyotip, gene uzaklık vb.) aynı CV'de
    0,838–0,849. Negatifler 4 kovaryatta eşleşmiş ama anotasyon sınıfında eşleşmemiş: pozitiflerin %80'i
    eski TAIR "ncRNA" biyotipli (negatiflerde %13), %79'u intergenik (negatiflerde %38).
  - **C1b (KALDI):** Aynı bağlam ve biyotip içinde (intergenik ∩ ncRNA, 62 poz / 39 neg) Dinük RF
    0,635–0,658, alt güven sınırı 0,499.
  - **v2 (KALDI):** Negatifler bağlam × biyotip katmanında yeniden eşleştirildi. Anotasyon kısayolu kapandı
    (C1 → 0,51), ama en kalabalık katmanda (62 pozitife 123 aday) uzunluk dengelenemedi: 4 kovaryat modeli
    0,663–0,687, dizi modeli 0,679–0,688 (V2-1b kaldı). Kalibrasyon kriteri de kaldı (V2-4).
  - **IV (KALDI):** Bkz. iddia 6.
- Kodda duruyor ve tekrarlanabilir (`run_matching_ensemble.py --design v1|v2`), ama iddia olarak kullanılmaz.

## 5. "Eşleştirmediğin özellik kısayola dönüşür" — YENİ, AYAKTA

- **İddia:** Fonksiyonel–fonksiyonel olmayan lncRNA sınıflandırmasında başarı, negatif tanımında
  eşleştirilmeyen özelliğe kayıyor:

  | Negatif tanımı | Açık kalan kısayol | Kanıt |
  |---|---|---|
  | Eşleştirilmemiş (N2a, N2b) | Uzunluk, GC | len + GC AUROC 0,814 / 0,857 |
  | 4 kovaryatta eşleştirilmiş (N1, v1) | Anotasyon sınıfı, genomik bağlam | dizi dışı kovaryat modeli 0,84 (C1) |
  | Bağlam × biyotipte eşleştirilmiş (v2) | Uzunluk | 4 kovaryat modeli 0,68 ≈ dizi modeli 0,685 (V2-1b) |

- **Tanım notu:** "İntergenik" burada "hiçbir protein kodlayan genle örtüşmeyen" demektir, "genlerden uzak"
  değil: intergenik pozitiflerin 50/66'sı (%76) bir kodlayan gene 1 kb'den yakın (medyan 292 bp);
  v2 negatiflerinde 86/126 (%68, medyan 588 bp). Sınıflandırma `kill_tests/context_spotcheck.py` ile
  listelenir. Bağımsız kaynakla (ThaleMine/Araport11 açıklamaları) 3 lokus karşılaştırıldı: AT2G32315 antisense
  (Araport11: "Natural antisense transcript overlaps with AT2G32310") doğrulandı; AT1G18745 intergenik ile tutarlı
  (örtüşme notu yok); AT4G15242 belirsiz (bizde AT4G15245'e antisense; Araport11 açıklaması yalnız "other_RNA" —
  eski TAIR lokuslarında örtüşme notu yazılmamış olabilir). Sistematik doğrulama yapılmadı.
- **Düzey:** Üç bağımsız negatif tasarımında ön kayıtlı testlerle.
- **Sınırlılık:** Yalnız Arabidopsis ve 84 pozitif. Biyotip kısayolu kısmen anotasyon tarihini
  (iyi çalışılmış eski TAIR lokusları) yansıtıyor olabilir; bu, "hangi lncRNA'lar fonksiyonel etiketi
  alıyor" sorusundaki seçilim yanlılığına işaret eder, ama bu veriyle ayrıştırılamaz.

## 6. Karıştırıcıların üstüne dizi sinyali — YENİ, AYAKTA (yokluk kanıtı değil)

- **İddia:** Uzunluk, GC, ekzon, izoform, bağlam, biyotip ve gene uzaklık bilindiğinde, dinükleotid
  kompozisyonu bu veriyle anlamlı bilgi eklemiyor.
- **Kanıt** (IV, `kill_tests/iv_incremental_value.py`, `results/kill_tests/iv_incremental_value.csv`,
  commit 2efd129; kriter koşmadan önce sabitlendi):

  | Topluluk | Model A (karıştırıcılar) | Model B (A + dinükleotid) | Δ [%95 GA] |
  |---|---|---|---|
  | E0 | 0,845 | 0,863 | +0,018 [−0,021, +0,057] |
  | E1 | 0,857 | 0,867 | +0,010 [−0,024, +0,047] |
  | E2 | 0,855 | 0,869 | +0,014 [−0,023, +0,052] |

  3-mer ile Δ −0,009 ile +0,005 arası.
- **Düzey:** Eşleştirilmiş bootstrap, aynı fold ve çekilişler.
- **Sınırlılık:** Yokluk kanıtı değildir: üst sınıra göre dizi en fazla ~+0,05 AUROC ekliyor olabilir.
  n = 84 pozitifle bundan küçük bir etkiyi gösterecek güç yok.

---

## Türler arası doğrulama (V5–V7) — ÖLÇÜLDÜ (26 Aralık 2026)

Ön-kayıt: [`docs/CROSS_SPECIES_VALIDATION.md`](CROSS_SPECIES_VALIDATION.md). Kod `03b099c`
(`kill_tests/validation/v_crossspecies.py`), çıktı `results/validation/crossspecies_v{5,6,7}_raw.csv`;
`PYTHONHASHSEED=1` ve `=2` birebir aynı. Birincil model Dinük RF. Referans çizgi A2 = 0,355 SD
(`v_motif_scale.py`, `v_motif_scale.csv`); geri çekilen 0,083 SD hiçbir yerde kullanılmıyor.

**V5 (yalnız ayçiçeği).**
- V5b (Arabidopsis bileşimi ekleme): ham ve normalize kolda denenen üç dozda da artış saptandı. En küçük
  doz 0,042 SD: ham +0,096 [+0,080, +0,113], normalize +0,083 [+0,067, +0,098]. 0,042 SD bir tespit
  eşiği değil, denenen en küçük dozdur. Eklenen diziler eğitim pozitiflerinden türediği için V5b bağımsız
  bir pozitif kontrol değildir.
- V5a (motif yerleştirme): dört model, iki kol ve 15 dozun hiçbirinde ön-kayıtlı ölçüt (alt %95 GA > 0)
  sağlanmadı (0/120), 0,579 SD'lik en yüksek kaymada bile. Artışlar negatiftir: Dinük RF, motif eklenince
  daha az "fonksiyonel" çağırıyor (0,579 SD'de ham −0,112, normalize −0,148). Duyarlılık kaymanın
  büyüklüğüne değil yönüne de bağlıdır; V5b sonucu genel bir duyarlılık kanıtı sayılamaz.

**V6 (yalnız ayçiçeği; yalnız 3-mer modelleri yorumlanır).** Hiçbir modelde fark > 0 değil. Ham kolda
3-mer SVM −0,030 [−0,051, −0,009], yani gerçek diziler karıştırılmışlardan az çağrılıyor; 3-mer RF −0,013
[−0,031, +0,004]. Normalize kolda ikisi de 0'ı kapsıyor: −0,012 [−0,037, +0,012] ve −0,001 [−0,021, +0,017].
Dinük RF için bu soru tanım gereği sorulamaz.

**V7 (7 türden 3'ü ölçüldü).** Dinük RF:

| Tür | n | Konum ham | Konum normalize | çağrı oranı GC Q1→Q4, ham | GC Q1→Q4, normalize |
|---|---|---|---|---|---|
| ayçiçeği | 5297 | −0,031 | 0,054 | 0,158 → 0,011 | 0,232 → 0,013 |
| pirinç | 1902 | −0,040 | **0,243** | 0,134 → 0,071 | 0,353 → 0,038 |
| mısır | 4793 | −0,079 | −0,117 | **0,018 → 0,124** | 0,123 → 0,006 |

- **Ön-kayıtlı öngörü tutmadı.** "Konum her türde < 0,2" pirinç/normalize'de, "GC gradyanı her türde düşer"
  mısır/ham'da bozuldu. Bu yüzden §6'nın "türler arası genelleme yok, 3. bulgu doğrulandı" hükmü verilemez;
  tablo tür bağımlılığı satırına düşer ve sebebi araştırılmadı. Konum için güven aralığı hesaplanmıyor,
  0,243 ile 0,2 arasındaki farkın belirsizliği bilinmiyor.
- **Ölçülmeyen türler:** domates, biber, kavak — Ensembl Plants release-63'te `ncrna/` dizini yok
  (26 Aralık 2026'da bakıldı, HTTP 404); soya — 200 nt üstü 202 dizi (< 500).
- **Biyotip:** mısır setinin tamamı `misc_non_coding`, ayçiçeği ve pirinç ağırlıkla genel `ncRNA`. Sonuçlar
  lncRNA değil "ncRNA anotasyonu" düzeyindedir.
- §5'in istediği mısır/domates tutarlılık kontrolü yapılmadı: `results/cross_species_results.csv` farklı bir
  sorgu setinde AUROC ve duyarlılık verir, Konum vermez; domates zaten ölçülmedi.

---

## Altyapı iddiaları (öldürme testi Blok A–B)

| Test | Sonuç | Not |
|---|---|---|
| A1 temiz klon | Geçti | `results/` ile maks. fark 0 (v0.2.3) |
| A2 yeni ortam | Geçti | `requirements.lock`'tan taze venv, fark 0 |
| A4 uç girdiler | Geçti (düzeltme sonrası) | İlk koşu 3/10: N'li dizi sessizce p = 0,666, yinelenen ID sessiz kayıp. `read_fasta` doğrulaması + ACGT normalizasyonu eklendi. Verilerde yalnız 1 Set A dizisi etkilendi; sonuçlar değişmedi |
| A5 skor tutarlılığı | Geçti | Sıra/ID bağımsız; tek tek ≤ 2,2e-16 |
| A6 özellik doğruluğu | Geçti | Elle hesapla birebir |
| B1 fold içi örtüşme | Geçti (düzeltme sonrası) | İlk koşu: homolog pozitif çifti fold'lar arasında. Homolojiye duyarlı gruplama eklendi; etki < 0,005 AUROC |
| B2 BLAST paralog | Geçti | 6 homolog çift; çıkarınca düşüş 0,001 |
| B3 sorgu–pozitif örtüşmesi | Geçti | 4 türde 0 |
| B6 yinelenen dizi | Geçti | 410 dizide 0 |

## Kodu olmayan sayılar — GERİ ÇEKİLDİ (19 Aralık 2026)

Bu belgenin başındaki kural — *her sayı bir betiğe, bir sonuç dosyasına ve bir commit'e bağlıdır* —
aşağıdaki sayılar için sağlanmıyordu. Bir özet notunda yazılmışlardı; üretecek kod repoda yok,
dolayısıyla yeniden üretilemiyorlar.

| Geri çekilen sayı | Durum |
|---|---|
| 4 katmanlı filtre mimarisi | Repoda uygulaması yok |
| 241 / 189 aday sayıları | Üreten betik repoda yok |
| 38 aday | Üreten betik repoda yok |
| %95,2 korunma | Üreten betik repoda yok |

**Bunlar rapora, maile, sunuma ve yayına girmez.** Yeniden kullanılmaları ancak üreten kod repoya
commit'lenir ve sonuç dosyasıyla birlikte koşulursa mümkündür; o durumda yeni sayılar olarak,
yeni commit damgasıyla girerler.

Bağımsız denetim (D. Sarel, 15 Aralık 2026) aynı sayıların kodunu repoda bulamadığını bildirdi;
bu bölüm o bulgunun kaydıdır. Aynı denetimin işaret ettiği **biber soğuk aşaması da hâlâ repoda
değildir** ve bu nedenle o aşamaya dayanan hiçbir sayı kullanılmamaktadır.

**`audit_ozet_raporu.md` kaldırıldı (26 Aralık 2026).** D. Sarel (22 Aralık) kökteki bu özetin CLAIMS.md
ile uyumlu olmadığını bildirdi. Sayıları uydurma ya da kodsuz değildir; her birinin repoda kaynağı vardır.
Sorun, kaynak göstermemesi, bu belgeden farklı özet istatistiği kullandığını söylememesi ve ölçümün
desteklediğinden güçlü yorum yazmasıdır:

| `audit_ozet_raporu.md` | Repodaki kaynağı | Bu belgeyle farkı |
|---|---|---|
| len+GC: N2b 0,846; N2a 0,810; N1 0,467 | `results/negative_covariate_controls_results.csv`, "Pooled OOF" sütunu | İddia 2 aynı dosyanın "5-Fold ort." sütununu verir (0,857 / 0,814 / 0,465). Aynı koşu, farklı özet |
| Δ +0,012 [−0,053, +0,076] | `results/audit/n1_evlncrnanet/run.log` (74 grup) | İddia 2'de o tarihte kaynağı kayıp −0,009 yazıyordu; `AUDIT_2026-11-30.md` O1 uyarınca bu sayıyla değiştirildi |
| B→A 0,740 → sızıntısız 0,599 | `results/cross_benchmark_results.csv`, Dinük(16) RF | Bu belgede iddia olarak yer almıyor |

Özetin "sahte başarı", "derin öğrenme üstünlüğü istatistiksel olarak yoktur" ve "modelin başarısı …
kaynaklanmaktadır" cümleleri desteklenmiyor: sıfırı kapsayan bir güven aralığı farkın gösterilemediğini
söyler, olmadığını değil.

Ayrıca 18–19 Aralık 2026 gecesi kodu kaydedilmemiş bir çalıştırmada üretilen altı kompozisyon-kayması
sayısı da geri çekilmiştir; gerekçeleri `docs/CROSS_SPECIES_VALIDATION.md`, Değişiklik 12'dedir.

**Kök sebep ve düzeltme.** Bu sınıfın tekrar oluşmasına açık bir kapı vardı: sonuçları damgalayan
`kill_tests/_common.py:record()`, commit'in "kirli" olup olmadığını `git diff --quiet HEAD -- '*.py'`
ile ölçüyordu. Bu komut yalnız **izlenen** dosyalardaki değişikliği görür; hiç commit'lenmemiş yeni
bir betiği görmez. Yani yeni bir betiğin ilk koşusu, o betiği içermeyen bir commit'in kimliğiyle
"temiz" damgalanıyordu — `results/kill_tests/summary.csv`'deki eski damgalar bu kusuru taşır ve
geriye dönük düzeltilemez. Damga tek kaynağa alındı (`_common.git_stamp`) ve izlenmeyen `.py` varsa
`-untracked` son eki ekleniyor; kırmızı-yeşil kanıtı `tests/test_git_stamp.py`.

## Açık sınırlılıklar (tüm iddialar için)

- EVLncRNAs 3.0'daki 59 Arabidopsis kaydının ne AGI'si ne accession'ı var (`data/raw/evlncrnas3_plant/unresolved_ath.csv`); negatif havuzdan yalnız 12-mer örtüşmesiyle dışlanabiliyorlar.
- Pozitif sayısı 84; tüm güven aralıkları bu yüzden geniş.
- Biberde ya da Solanaceae'de deneysel olarak doğrulanmış lncRNA seti yok.
- Bağımsız dış doğrulama (protokol Blok F) yapılmadı.
