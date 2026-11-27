"""
FX karar kuralı (koşmadan önce sabitlendi). fx_f1_signal.py ve fx_f2_power.py çıktılarını okur.
  F1 ve F1b geçerse                      -> "Gerçekten iyi olabilir"
  F1 geçer, F1b kalırsa                  -> "Motif versiyonu büyük ihtimalle olmaz" (sinyal kompozisyondan)
  F1 kalır, F2 herhangi bir f ≤ 0.6'da yakalarsa -> "Büyük ihtimalle olmaz" (hat o yoğunlukta görebilirdi, görmedi;
                                                  karar metni yakalanabilen en küçük f'yi açıkça yazar)
  F1 kalır, F2 f=0.6'da da yakalayamazsa         -> "Belirsiz — veri yetersiz"
  (Değişiklik 8: eşik 0.4 -> 0.6; gerçek veri görülmeden, CNN kapasite testi üzerine.)
"""
import os

import _common as C
import pandas as pd

T = pd.read_csv(os.path.join(C.RES, "fx_f1_summary.csv"))
P = pd.read_csv(os.path.join(C.RES, "fx_f2_power.csv"))
f1 = (T[(T.test == "F1") & (T.temsil == "CNN")].alt > 0).sum() >= 2
f1b = (T[T.test == "F1b fark"].alt > 0).sum() >= 2
f2 = bool(P.yakalandı.any())
f2min = P[P.yakalandı].f.min() if P.yakalandı.any() else None
if f1 and f1b:
    v = "GERÇEKTEN İYİ OLABİLİR — karıştırıcılardan bağımsız, kompozisyonla açıklanmayan dizi sinyali var"
elif f1:
    v = "MOTİF VERSİYONU BÜYÜK İHTİMALLE OLMAZ — sinyal var ama kompozisyondan geliyor"
elif f2:
    v = (f"BÜYÜK İHTİMALLE OLMAZ — hat pozitiflerin %{int(100 * f2min)}'ine yerleştirilmiş bir motifi yakalayabiliyordu, "
         f"gerçek veride karıştırıcılardan bağımsız sinyal görmedi. Daha seyrek (pozitiflerin %{int(100 * f2min)}'inden "
         "azında bulunan) motifleri bu veriyle göremeyiz.")
else:
    v = "BELİRSİZ — VERİ YETERSİZ: hat, pozitiflerin %60'ına yerleştirilmiş bir motifi bile yakalayamadı"
print(f"F1 {'geçti' if f1 else 'kaldı'} | F1b {'geçti' if f1b else 'kaldı'} | F2 (f≤0.6) "
      f"{'yakalandı' if f2 else 'yakalanamadı'}\n\nKARAR: {v}")
C.record("FX Karar", f1 and f1b, v)
