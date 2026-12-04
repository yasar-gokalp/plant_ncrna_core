# Tool 1 doğrulaması: bilerek eklenen kusurlar (3 Aralık 2026)

## Soru

Tool 1'in ön kayıtlı kriterleri, doğru cevabı bildiğimiz veri setlerinde doğru karar veriyor mu? Kusur varken yakalıyor mu, yokken yanlış alarm veriyor mu?

## Yöntem

- **Veri:** Araport11 ncRNA havuzu (3551 lokus, ≥200 nt). Etiketler yapay, bu yüzden her senaryonun doğru cevabı biliniyor. Gerçek EVLncRNAs pozitifleri simülasyonlarda kullanılmadı.
- **Model ve kriterler:** Tool 1'in kendi model, eşleştirme ve grup fonksiyonları ile ön kayıtlı eşikler kullanıldı: C1, V2-3, C4, B1. Hiçbir eşik değiştirilmedi.
- **Tekrar sayıları:** Her senaryo 30 tekrar. C4 permütasyon testi (50 permütasyon) S3'te 10 tekrarda, S0'da ayrıca 40 tekrarda koşuldu.

| Senaryo | Doğru cevap | Sonuç |
|---|---|---|
| S0: sinyal yok, Tool 1 eşleştirmesi | Sinyal yok | AUROC medyanı 0,499. C4 yanlış alarm 0/40. V2-3 yanlış alarm 4/40 (%10) |
| S1: uzunluk/GC kısayolu, naif negatif | Kısayol var | AUROC 0,756 (sahte). C1 bayrağı 30/30 |
| S1: aynı pozitifler, Tool 1 eşleştirmesi | Kısayol giderilmeli | AUROC 0,500. Sinyal iddiası 0/30 |
| S2: izoform sızıntısı, naif KFold | Sızıntı var | AUROC 0,784 (sahte). B1: tekrar başına medyan 105,5 sızan çift |
| S2: aynı veri, Tool 1 grup CV | Sızıntı giderilmeli | AUROC 0,486. B1: 0 çift |
| S3: zayıf sinyal (b=0,5) | Sinyal var | AUROC 0,545. C4 3/10 yakaladı |
| S3: orta sinyal (b=1,0) | Sinyal var | AUROC 0,673. C4 9/10 yakaladı. Kısayol bayrağı 0/30 |
| S3: güçlü sinyal (b=1,5) | Sinyal var | AUROC 0,811. C4 10/10 yakaladı |

**Gerçek kohort** (84 EVLncRNAs pozitifi ve 84 eşleşmiş kontrol, aynı denetim, 10 tohum):

- Dinükleotid RF AUROC medyanı 0,714 (aralık 0,700–0,754).
- C4 geçti. C1 kısayol bayrağı yok (kovaryat AUROC 0,505). B1'de 0 çift.
- 30 null tekrarının hiçbiri gerçek medyana ulaşmadı (null en yüksek 0,604).
- Gerçek etki büyüklüğü, simülasyondaki "orta" ile "güçlü" sinyal arasında.

## Bulgular

1. **Tool 1 eklenen iki kusuru da yakalıyor ve gideriyor.**
   - Uzunluk/GC kısayolu: C1 30/30 tekrarda bayrak kaldırdı. Eşleştirme sonrası sahte başarı 0,756'dan 0,500'e indi.
   - İzoform sızıntısı: B1 her tekrarda sızıntıyı saydı. Grup CV sahte başarıyı 0,784'ten 0,486'ya indirdi.
2. **C4 (permütasyon) kalibre.** Sinyal yokken 40 tekrarda 0 yanlış alarm verdi. Orta güçteki sinyalde gücü 9/10.
3. **V2-3 tek başına fazla iyimser.** Sinyal yokken 40 tekrarın 4'ünde (%10) "sinyal var" dedi; bu oranın %2,5 civarında olması beklenirdi. Sebep, OOF skorları üzerindeki bootstrap'in eğitim varyansını görmemesi. İzoform kümeli veride transkript düzeyi bootstrap yanlış alarmı %23'e çıkarıyor (7/30); grup düzeyi bootstrap bunu %7'ye (2/30) indiriyor.
4. **84 pozitifle zayıf etkiler görülemez.** Zayıf sinyalde (AUROC ~0,55) C4 tekrarların yalnızca 3/10'unda yakaladı.

## Öneri (yalnızca simüle veriye dayanarak; gerçek veride hiçbir eşik ayarlanmadı)

- Sinyal kararı C4 permütasyon testine bağlansın. V2-3 güven aralığı tanımlayıcı olarak raporlansın.
- Bootstrap grup düzeyine (`merged_groups`) geçsin. Gerçek veride sonuç değişmiyor: V2-3 10/10 tohumda geçiyor, C1 bayrağı 0/10.
- Bu iki değişiklik protokole değişiklik (amendment) olarak işlensin.

## Tekrar üretmek için (toplam ~35 dk, 2 çekirdek)

```bash
python kill_tests/validation/v_planted.py --reps 30 --perm-reps 10 --n-perm 50                          # ~16 dk
VP_BOOT=group python kill_tests/validation/v_planted.py --reps 30 --perm-reps 0 --only S0,S2,S3 --tag _groupboot  # ~4 dk
VP_BOOT=group python kill_tests/validation/v_planted.py --reps 40 --perm-reps 40 --n-perm 50 --only S0 --tag _S0calib  # ~11 dk
python kill_tests/validation/v_real_vs_null.py                                                         # ~1 dk
python kill_tests/validation/v_figure.py
```

## Ek 1: Genomik bağlam / anotasyon kısayolu (S4, `v_context.py`)

Pozitifler, gerçek pozitiflerle aynı bağlam × biyotip dağılımında ama rastgele seçildi; bilinçli dizi sinyali yok (30 tekrar).

| | S4 (dizi sinyali yok) | Gerçek kohort |
|---|---|---|
| C1 geniş kovaryat bayrağı | 30/30 | 10/10 |
| Dinükleotid AUROC (medyan) | 0,646 | 0,714 |
| "Sinyal var" (V2-3) oranı | %87 | %100 |
| Yalnız intergenik AUROC | 0,635 | 0,652 |
| Yalnız ncRNA biyotipi AUROC | 0,507 (kontrol n=3) | 0,521 (kontrol n=13) |

C1 kısayolu her seferinde yakalıyor. Ancak bağlam/biyotip farkı tek başına ~0,65 AUROC'luk sahte bir "dizi sinyali" üretiyor ve
C2'nin yalnız-intergenik kontrolü bunu gidermiyor. Gerçek 0,714'ün büyük kısmı bu kısayolla açıklanabilir; ncRNA biyotipi içinde
sinyal kayboluyor, ama bu katmanda kontrol sayısı (13) "sinyal yok" demeye yetmez.

## Ek 2: Kodlama-potansiyeli araçlarıyla karşılaştırma (`v_consensus.py`, `v_pfam.py`; aynı 84+84 kohort)

| Araç | Soru | AUROC [%95 GA, gen grubu] | Tool 1 ile Spearman ρ |
|---|---|---|---|
| Tool 1 (Dinük RF) | fonksiyonel mi | 0,721 [0,634, 0,801] | — |
| EVlncRNA-net | fonksiyonel mi | 0,733 [0,658, 0,806] | 0,79 |
| CPC2 | kodlar mı | 0,578 [0,475, 0,674] | 0,24 |
| PlantLncBoost | kodlar mı | 0,569 [0,489, 0,644] | 0,13 |

Pfam (yalnız anlamlı zincir, gathering eşiği): pozitiflerin 7/84'ünde, kontrollerin 1/84'ünde alan (ZPR, SCOOP/PROSCOOP, Chromo,
Ribosomal_L19 vb.). Konsensüs "kodlamaz" alt kümesinde Tool 1 AUROC 0,740. Kodlama araçları bu soruyu ayıramıyor ve Tool 1 onların
kopyası değil; konsensüs, referans pozitif setindeki olası mikroprotein kayıtlarını işaretledi.

## Sınırlar

- Simülasyondaki sinyal (CpG o/e artığı) yapay bir bileşim sinyali. Biyolojik fonksiyonun ta kendisi değil; yalnızca aracın sinyali gördüğünü ve kısayolu ayırdığını sınıyor.
- C4'ün S3'teki gücü 10 tekrardan ölçüldü, bu yüzden kaba bir tahmin.
- Tek tür (Arabidopsis) kullanıldı. Başka bir tahminciye (CPC2, PlantLncBoost) ya da başka bir türe uygulama henüz yapılmadı.
- Sayılar v0.4.0 ile (stabil argsort) yeniden üretildi; ilk sürüme göre en fazla 0,01 oynadı, hiçbir karar değişmedi. Artık makineden bağımsızdır.
