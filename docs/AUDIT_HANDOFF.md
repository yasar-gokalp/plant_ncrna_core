# Bağımsız denetim için devir notu — plant_ncrna_core (Tool 1)

Yazıldı: 30 Kasım 2026, önceki uzun sohbetin sonunda. Amaç: yeni bir sohbette Tool 1'i **sıfır güvenle**, baştan
denetlemek. Önceki sohbetin vardığı sonuçlar burada özetleniyor ama **hiçbiri doğru kabul edilmemeli**: her iddia
dosyadan ve yeniden çalıştırmadan doğrulanmalı.

## 0. Önce bunları yap (durum tespiti)

```bash
cd ~/Desktop/plant_ncrna_core
export PY=~/Desktop/EVlncRNA_net/EVLncRNA-net/venv/bin/python   # her yeni terminalde gerekli
git status --short; git log --oneline -8; git tag
```

Bilinen commit'lenmemiş olabilecek dosyalar (git status ile doğrula):
- `kill_tests/fm_common.py`, `fx_fm_g0.py`, `fm_embed.py`, `fx_fm.py`, `fx_posthoc_motif_increment.py`
- `kill_tests/fx_common.py` (Değişiklik 10: `planted_map` içinde `for t in sorted(chosen)`)
- `docs/kill_test_protocol.md` **eski**: Değişiklik 8–11 ve FX/FX-FM sonuçları yok. Güncel hali Claude Doc'ta:
  https://claude.ai/artifact/Hzf4YKQ8JXk65gncP9y75g (yeniden dışa aktarılıp üstüne yazılmalı)
- Bekleyen sonuç: `logs/kt_fx_posthoc.log` (post-hoc motif artışı, Değişiklik 11). Bitti mi, bak.

## 1. Tool 1 nedir

Arabidopsis "fonksiyonel lncRNA" sınıflandırıcılarını (EVlncRNA-net dahil) ve kendi k-mer/RF modelimizi denetleyen,
ön-kayıtlı "öldürme testleri" takımı. Ana sorular: sızıntı var mı, model diziden mi yoksa karıştırıcılardan mı
öğreniyor, sinyal tekrarlanıyor mu. Sonuç: bir denetleyici (audit) aracı; skorlayıcı değil.

Kilit dosyalar: `README.md` (bulgular tablosu, satır 1–6), `docs/CLAIMS.md` (iddia defteri), `docs/DEFENSE_NOTES.md`
(savunma S&C), `kill_tests/README.md`, `results/kill_tests/summary.csv` (tüm test kayıtları; `[v2]` önekli satırlar v2
tasarımı), `evlncrnanet_audit/` (EVlncRNA-net kanıtları).

Son tag: v0.3.2. Sonraki commit'ler: f2cb115 (docs), fed90b7 (FX betikleri).

## 2. Önceki sohbetin vardığı sonuçlar (DOĞRULANACAK, kabul edilmeyecek)

1. EVlncRNA-net: sızıntılı öğeler çıkarılınca AUROC 0,920 → 0,895 (GA'lar örtüşüyor); duyarlılık 0,72 → 0,63; MCC
   0,66 → 0,58; gen düzeyinde yeniden eğitim 0,849.
2. Eşleşmemiş negatifler uzunluk/GC kısayolu veriyor: yalnız uzunluk+GC 0,814 (Ensembl lncRNA), 0,857 (mRNA), eşleşmişte 0,465; 200 nt merkez kırpma: EVlncRNA-net 0,864 → 0,591.
3. Arabidopsis'te eğitilen modeller türler arası yanlış kalibre; "konum" metriği domates 0,85, biber 0,92, Arabidopsis −0,09, pirinç −0,41; tür içi hata GC ile ilişkili ("along GC" geri çekildi).
4. Geri çekildi: iddia 4 ve biber sıralama önerisi.
5. Kısayol, eşlenmeyen karıştırıcıya kayıyor (v1'de biyotip; v2'de uzunluk: V2-1b karıştırıcılar 0,68 ≈ dizi 0,685).
6. Karıştırıcıların üstünde gösterilebilir dizi sinyali yok (IV: Δ +0,010 … +0,018, tüm GA'lar 0'ı içeriyor).
- FX (CNN, adversarial): F1 1/3, F1b 1/3 → "büyük ihtimalle olmaz". **F2'nin "%20" yorumu geri çekildi** (Değişiklik 11:
  pozitif kontrol motifsiz taban çizgiye göre ölçülmüyordu).
- FX-FM (PlantRNA-FM gömmeleri): G1 kurala göre geçti ama motif artışı ~0 (FM motife kör); G2 1/3 (+0,032, +0,027,
  +0,017) → kurala göre "büyük ihtimalle olmaz", özünde muhtemelen "ölçülemez".

## 3. Denetim listesi (öneri; yeni sohbet genişletebilir)

### A. Rezil hata taraması (önce bunlar)
- [ ] **Belirlenimlilik:** Python `set`/`dict` sırası + RNG birlikte kullanılan her yeri ara (Değişiklik 10'daki hata
      türü): `grep -n "for .* in .*set(\|in chosen\|random\|rng\." kill_tests/*.py *.py`. Önemli betikleri
      `PYTHONHASHSEED=1` ve `=2` ile çalıştırıp çıktıları karşılaştır.
- [ ] **Temiz klon:** repo'yu `/tmp`'ye klonla, README'deki adımlarla yeniden üret, `summary.csv` ve sonuç CSV'leriyle
      fark al.
- [ ] **Sayı izlenebilirliği:** README, CLAIMS ve DEFENSE_NOTES'taki **her sayıyı** bir sonuç dosyasına ve satırına
      bağla. Bağlanamayan sayı = hata.
- [ ] **Etiket yönü:** pozitif = 1 her yerde aynı mı; AUROC'lar ters çevrilmiş olabilir mi (0,5'in altı değerler).
- [ ] **Sızıntı:** CV fold'larında aynı gen/izoform/homolog iki tarafa düşüyor mu (B1, B6 yeniden; havuzdaki
      AT2G22482.1 ⊂ AT2G07585.1 alt dize kopyası hâlâ duruyor).
- [ ] **Bootstrap:** eşleştirilmiş mi (aynı id'ler A ve B'de), id düzeyinde mi, tekrar sayısı 2000 mi.

### B. Biyolojik anlam kontrolleri
- [ ] **Genom bağlamı tanımları** (`annotation_context.py`): intergenik / antisense / intronik / örtüşen. Rastgele 20
      lokusu ThaleMine veya Araport JBrowse'da elle kontrol et (önceki kontrol yalnız 3 lokustu: 1 doğrulandı, 1 tutarlı,
      1 belirsiz). "İntergenik"lerin %76'sı bir kodlayan genin 1 kb yakınında: bu tanım savunulabilir mi?
- [ ] **Biyotip:** Araport11 "lncRNA" ve "ncRNA" ayrımı doğru eşleniyor mu; ncRNA sınıfına snoRNA/miRNA öncülü gibi
      lncRNA olmayanlar karışmış mı?
- [ ] **Kodlama potansiyeli:** Fickett TESTCODE için CPAT'ın insan tablolarını mı kullandık? Bitki için uygun mu?
      En uzun ORF hesabı her iki iplikte mi, yalnız sense'te mi?
- [ ] **k-mer frekansı:** geçerli k-mer sayısına normalize (A4 düzeltmesi); N içeren dizilerde doğru mu.
- [ ] **Pozitif seti:** 84 pozitif gerçekten "deneysel fonksiyonlu" mu; kaynakları (EVlncRNA) ve tür filtresi doğru mu.
- [ ] **Eşleştirme:** 4 kovaryatla (uzunluk, GC, ekzon, izoform) eşleşmiş negatiflerin dağılımları pozitiflerle gerçekten
      örtüşüyor mu (SMD < 0,1?).

### C. İstatistik ve tasarım
- [ ] Ön-kayıtlı kriterler ile sonuçlar sonradan uyarlanmış mı? Protokoldeki her değişikliğin tarihi sonuçtan önce mi?
- [ ] Çoklu karşılaştırma: kaç test koşuldu, kaçı "geçti"; tesadüfen geçme olasılığı.
- [ ] Pozitif kontrollerin hepsi taban çizgiye göre mi ölçülüyor (Değişiklik 11 dersi; F2 ve G1 dışında başka yerde
      aynı kusur var mı, örneğin C4 permütasyon ya da C5 kırpma testleri)?

### D. Belgeler
- [ ] Protokolü Claude Doc'tan yeniden dışa aktar; CLAIMS / DEFENSE_NOTES / README'ye FX, FX-FM ve Değişiklik 11'i işle.
- [ ] Yeni tag (öneri v0.4.0) yalnız A–C temizse.

## 4. Çalışma kuralları (önceki sohbetten)
- Kriter, sonuç görülmeden yazılır; değişiklikler tarih ve gerekçeyle protokole eklenir, eski hali silinmez.
- Uzun koşular: `OMP_NUM_THREADS=2 ... nohup nice -n 19 taskset -c 0,1 "$PY" ... > logs/x.log 2>&1 &`
  (CNN `torch.set_num_threads(os.cpu_count())` yaptığı için env değişkeni yetmez, `taskset` gerekir).
- Hocalar: Deniz Hoca ve İlker Hoca. Kullanıcı Türkçe, doğrudan ve dürüst sürtünmeyi tercih ediyor.

## 5. Kapsam dışı
Biber × soğuk projesi (`~/Desktop/pepper_cold`, plan: https://claude.ai/artifact/V1FpeiKLTcuN9zTy7kuYA6) ayrı bir iş;
bu denetimde yalnız Tool 1'in denetleyici olarak güvenilirliği önemli, çünkü biber projesi onu kullanacak.
