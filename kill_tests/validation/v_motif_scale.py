"""
v_motif_scale.py — Ölçek kalibrasyonu: yerleştirilen motifin kompozisyonda yarattığı kaymayı,
Arabidopsis sınıf farkı ve tür farkıyla AYNI birimde (SD) ölçer.

Neden gerekli. score_fasta_kmer.py küresel k-mer frekansı ölçer; lokal bir motifi ancak
kompozisyonu kaydırdığı ölçüde "görür". Dolayısıyla V5 pozitif kontrolünün ne sınadığı,
yerleştirilen motifin kaç SD'lik kayma yarattığına bağlıdır. Bu betik o ölçeği V5/V6/V7
koşulmadan ÖNCE ölçer.

Bu betik HÜKÜM VERMEZ ve EŞİK KOYMAZ. Geçme/kalma üretmez, summary.csv'ye yazmaz.
Yalnız ölçüm üretir; ön-kayıt (docs/CROSS_SPECIES_VALIDATION.md) bu sayılara atıf yapar.

Birim. Her özellik (dinükleotid / 3-mer) için:
    standart kayma = |fark| / SS_havuz
SS_havuz = Arabidopsis Set A'nın sınıf-içi birleşik standart sapması (pozitif ve negatif
ayrı ayrı varyans, pooled). Üç ölçüm de AYNI SS_havuz'a bölünür; bu yüzden doğrudan
karşılaştırılabilirler. Her ölçüm için özellikler üzerinden ortalama ve en büyük raporlanır.

Ölçümler:
  A  sınıf etkisi : Ath Set A pozitif vs negatif (EŞLEŞTİRİLMEMİŞ). Skorlayıcının eğitildiği
                    ayrımın büyüklüğü; uzunluk/GC/bağlam karıştırıcıları içinde.
  A2 sınıf etkisi : Ath pozitif vs EŞLEŞTİRİLMİŞ negatif (E0 topluluk çekilişi, fx_common.load_items).
                    Karıştırıcılar dengelendikten sonra kalan gerçek kompozisyon farkı. İki referans
                    çizgisi de raporlanır; hangisinin V5 hükmünde birincil olduğunu ön-kayıt söyler.
  B  motif dozu   : aynı dizi alt kümesine {1, 2, 4, 8, 16} kopya 10-mer yerleştirmenin
                    (fx_common.planted_map, yer değiştirmeli; uzunluk ve GC korunur)
                    yarattığı ortalama kompozisyon kayması + medyan kapsam.
  C  tür etkisi   : Ath Set A pozitif vs ayçiçeği ncRNA (>= 200 nt).

Alt küme (B için). planted_map, kopyaları motif_len*2 adımlı yuvalara yerleştirir; 16 kopya
için yeterli yuvası olmayan kısa diziler dışarıda kalır. Dozlar arası karşılaştırma bozulmasın
diye TÜM dozlarda aynı alt küme kullanılır: en yüksek kopya sayısına yetecek uzunluktaki
pozitifler. Alt kümenin boyutu ve medyan uzunluğu raporlanır; 50'nin altındaysa NET HATA verir.

Belirlenimcilik. Tüm tohumlar sabit (motif/yerleşim tohumu 11, planted_map varsayılanı).
Küme üzerinde RNG ile gezilmez (planted_map sorted() kullanır, Değişiklik 10).

A2 için Set A dışında EVLncRNAs kohortu ve cache/kt_pool.pkl gerekir; eksikse NET HATA verir,
sessizce atlanmaz.

Çalıştırma: python kill_tests/validation/v_motif_scale.py [--copies 1,2,4,8,16] [--motif-len 10]
Çıktı:      results/validation/v_motif_scale.csv, v_motif_scale.md
"""
import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import _common as C  # noqa: E402  (repo kökünü sys.path'e ekler, cwd'yi köke alır)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import fx_common as FX  # noqa: E402
import run_cross_benchmark_rf_svm as R  # noqa: E402

OUT_DIR = os.path.join(C.ROOT, "results", "validation")
HA_NCRNA = os.path.join(C.ROOT, "data", "helianthus", "ha_ncrna.fa")
MIN_SUBSET = 50
MIN_LEN_QUERY = 200
SPACES = ("Dinük(16)", "3-mer(64)")


def commit_stamp():
    """results satırına commit damgası; commitlenmemiş .py varsa -dirty (denetim bulgusu H4)."""
    try:
        h = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=C.ROOT, text=True,
                                    stderr=subprocess.DEVNULL).strip()
        if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "*.py"], cwd=C.ROOT,
                          stderr=subprocess.DEVNULL).returncode != 0:
            h += "-dirty"
        return h
    except Exception:
        return "?"


def feats_of(seq_list):
    """Skorlayıcının kendi özellik çıkarıcısı (score_fasta_kmer.feats ile aynı R.features)."""
    return R.features(pd.DataFrame({"seq": list(seq_list)}))


def pooled_sd(Xpos, Xneg):
    """Sınıf-içi birleşik SS (özellik başına). Sıfıra bölmeyi engelle."""
    n1, n0 = len(Xpos), len(Xneg)
    if n1 < 2 or n0 < 2:
        raise SystemExit(f"HATA: birleşik SS için her sınıfta >= 2 dizi gerekli (pos={n1}, neg={n0}).")
    v = ((n1 - 1) * Xpos.var(0, ddof=1) + (n0 - 1) * Xneg.var(0, ddof=1)) / (n1 + n0 - 2)
    sd = np.sqrt(v)
    return np.where(sd < 1e-12, np.nan, sd)


def std_shift(diff, sd):
    """Özellik başına |fark| / SS -> (ortalama, en büyük, en büyük özelliğin indeksi)."""
    z = np.abs(diff) / sd
    if np.all(np.isnan(z)):
        raise SystemExit("HATA: tüm özelliklerde SS ~ 0; standart kayma hesaplanamaz.")
    return float(np.nanmean(z)), float(np.nanmax(z)), int(np.nanargmax(z))


def slot_count(L, motif_len):
    """planted_map'in o dizide açabildiği yuva sayısı (yerleşim geometrisinin birebir aynısı)."""
    a = (L - FX.L_MAX) // 2 if L > FX.L_MAX else 0
    b = a + min(L, FX.L_MAX)
    return len(np.arange(a, max(a + 1, b - motif_len), motif_len * 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--copies", default="1,2,4,8,16", help="motif kopya sayıları (virgülle)")
    ap.add_argument("--motif-len", type=int, default=10)
    a = ap.parse_args()
    copies = [int(x) for x in a.copies.split(",")]
    if min(copies) < 1:
        raise SystemExit("HATA: kopya sayısı >= 1 olmalı.")
    os.makedirs(OUT_DIR, exist_ok=True)

    # ---------- veri ----------
    A = R.load_set_A()
    Aa = A[(A["species"] == "Arabidopsis thaliana").values].reset_index(drop=True)
    pos_df = Aa[Aa["label"] == 1].reset_index(drop=True)
    neg_df = Aa[Aa["label"] == 0].reset_index(drop=True)
    if pos_df.empty or neg_df.empty:
        raise SystemExit(f"HATA: Set A Arabidopsis'te pozitif={len(pos_df)}, negatif={len(neg_df)}.")

    if not os.path.exists(HA_NCRNA):
        raise SystemExit(f"HATA: ayçiçeği ncRNA FASTA'sı yok: {HA_NCRNA}. "
                         "Önce indirin; bu betik eksik dosyayı sessizce atlamaz.")
    ha = {t: s for t, s in R.read_fasta(HA_NCRNA).items() if len(s) >= MIN_LEN_QUERY}
    if len(ha) < MIN_SUBSET:
        raise SystemExit(f"HATA: ayçiçeğinde >= {MIN_LEN_QUERY} nt dizi sayısı {len(ha)} (< {MIN_SUBSET}).")

    try:
        pos_items, ens, _conf, seqs = FX.load_items()
    except Exception as e:
        raise SystemExit(f"HATA: eşleştirilmiş negatifler (A2) yüklenemedi: {type(e).__name__}: {e}. "
                         "A2 referans çizgisi olmadan bu betik çalışmaz; eksik veriyi tamamlayın.")
    mneg_ids = sorted({t for d in ens[0] for t in d.id})
    mpos_ids = list(pos_items.id)
    if len(mneg_ids) < MIN_SUBSET or len(mpos_ids) < MIN_SUBSET:
        raise SystemExit(f"HATA: E0 çekilişinde pozitif={len(mpos_ids)}, eşleştirilmiş negatif={len(mneg_ids)}.")

    Fpos, Fneg = feats_of(pos_df["seq"]), feats_of(neg_df["seq"])
    Fha = feats_of([ha[t] for t in sorted(ha)])
    Fmpos = feats_of([seqs[t] for t in mpos_ids])
    Fmneg = feats_of([seqs[t] for t in mneg_ids])

    # ---------- B için alt küme: en yüksek kopya sayısına yetecek pozitifler ----------
    cmax = max(copies)
    keep = [i for i, s in enumerate(pos_df["seq"]) if slot_count(len(s), a.motif_len) >= cmax]
    sub = pos_df.iloc[keep].reset_index(drop=True)
    if len(sub) < MIN_SUBSET:
        raise SystemExit(
            f"HATA: {cmax} kopyaya yetecek uzunlukta yalnız {len(sub)} pozitif var (< {MIN_SUBSET}). "
            f"--copies ile en yüksek kopya sayısını düşürün.")
    sub_seqs = {t: s for t, s in zip(sub["id"], sub["seq"])}
    sub_ids = list(sub["id"])
    sub_len_med = float(np.median([len(s) for s in sub["seq"]]))
    Fsub = feats_of([sub_seqs[t] for t in sub_ids])

    rows = []
    stamp = commit_stamp()
    print(f"Set A Ath: pozitif {len(pos_df)}, negatif {len(neg_df)} | ayçiçeği >= {MIN_LEN_QUERY} nt: {len(ha)}")
    print(f"E0 eşleştirilmiş: pozitif {len(mpos_ids)}, negatif {len(mneg_ids)}")
    print(f"B alt kümesi ({cmax} kopya yuvası olan pozitifler): n = {len(sub)}, medyan uzunluk {sub_len_med:.0f} nt")

    for sp in SPACES:
        sd = pooled_sd(Fpos[sp], Fneg[sp])
        nfeat = Fpos[sp].shape[1]

        # A — sınıf etkisi (referans çizgi)
        m, mx, j = std_shift(Fpos[sp].mean(0) - Fneg[sp].mean(0), sd)
        rows.append({"uzay": sp, "ölçüm": "A sınıf etkisi (Ath poz vs neg)", "kopya": "", "kapsam": "",
                     "ortalama_SD": round(m, 4), "en_büyük_SD": round(mx, 4), "en_büyük_özellik": j,
                     "n": f"{len(pos_df)} vs {len(neg_df)}", "özellik_sayısı": nfeat, "commit": stamp})
        print(f"[{sp}] A  sınıf etkisi (eşleşmemiş) : ortalama {m:.3f} SD | en büyük {mx:.3f} SD")

        # A2 — eşleştirilmiş negatif; AYNI paydayla (karşılaştırılabilir) ve kendi paydasıyla (şeffaflık)
        dm = Fmpos[sp].mean(0) - Fmneg[sp].mean(0)
        m2, mx2, j2 = std_shift(dm, sd)
        rows.append({"uzay": sp, "ölçüm": "A2 sınıf etkisi (eşleştirilmiş neg, Set A SS)", "kopya": "", "kapsam": "",
                     "ortalama_SD": round(m2, 4), "en_büyük_SD": round(mx2, 4), "en_büyük_özellik": j2,
                     "n": f"{len(mpos_ids)} vs {len(mneg_ids)}", "özellik_sayısı": nfeat, "commit": stamp})
        print(f"[{sp}] A2 sınıf etkisi (eşleştirilmiş): ortalama {m2:.3f} SD | en büyük {mx2:.3f} SD")
        sd_m = pooled_sd(Fmpos[sp], Fmneg[sp])
        m3, mx3, j3 = std_shift(dm, sd_m)
        rows.append({"uzay": sp, "ölçüm": "A2 sınıf etkisi (eşleştirilmiş neg, kendi SS)", "kopya": "", "kapsam": "",
                     "ortalama_SD": round(m3, 4), "en_büyük_SD": round(mx3, 4), "en_büyük_özellik": j3,
                     "n": f"{len(mpos_ids)} vs {len(mneg_ids)}", "özellik_sayısı": nfeat, "commit": stamp})
        print(f"[{sp}] A2 (kendi SS, bilgi)          : ortalama {m3:.3f} SD | en büyük {mx3:.3f} SD")

        # B — motif dozu (aynı alt küme, tek fark motif)
        for c in copies:
            pm, motif, chosen = FX.planted_map(sub_seqs, sub_ids, 1.0, motif_len=a.motif_len, copies=c, seed=11)
            if len(chosen) != len(sub_ids):
                raise SystemExit(f"HATA: frac=1.0 olmasına rağmen {len(chosen)}/{len(sub_ids)} dizi seçildi.")
            Fp = feats_of([pm[t] for t in sub_ids])
            m, mx, j = std_shift(Fp[sp].mean(0) - Fsub[sp].mean(0), sd)
            cov = float(np.median([c * a.motif_len / len(sub_seqs[t]) for t in sub_ids]))
            rows.append({"uzay": sp, "ölçüm": "B motif dozu", "kopya": c, "kapsam": round(cov, 4),
                         "ortalama_SD": round(m, 4), "en_büyük_SD": round(mx, 4), "en_büyük_özellik": j,
                         "n": len(sub_ids), "özellik_sayısı": nfeat, "commit": stamp})
            print(f"[{sp}] B {c:>2} kopya          : kapsam %{cov*100:.1f} | ortalama {m:.3f} SD | en büyük {mx:.3f} SD")

        # C — tür etkisi
        m, mx, j = std_shift(Fpos[sp].mean(0) - Fha[sp].mean(0), sd)
        rows.append({"uzay": sp, "ölçüm": "C tür etkisi (Ath poz vs ayçiçeği)", "kopya": "", "kapsam": "",
                     "ortalama_SD": round(m, 4), "en_büyük_SD": round(mx, 4), "en_büyük_özellik": j,
                     "n": f"{len(pos_df)} vs {len(ha)}", "özellik_sayısı": nfeat, "commit": stamp})
        print(f"[{sp}] C tür etkisi        : ortalama {m:.3f} SD | en büyük {mx:.3f} SD")
        print()

    T = pd.DataFrame(rows)
    csv = os.path.join(OUT_DIR, "v_motif_scale.csv")
    T.to_csv(csv, index=False)

    prim = T[T.uzay == SPACES[0]]
    ref = prim[prim["ölçüm"].str.startswith("A sınıf")].iloc[0]
    ref2 = prim[prim["ölçüm"].str.startswith("A2 sınıf etkisi (eşleştirilmiş neg, Set A SS)")].iloc[0]
    spc = prim[prim["ölçüm"].str.startswith("C")].iloc[0]
    dose = prim[prim["ölçüm"] == "B motif dozu"]
    with open(os.path.join(OUT_DIR, "v_motif_scale.md"), "w") as fh:
        fh.write(f"# Motif ölçek kalibrasyonu ({SPACES[0]}, commit {stamp})\n\n")
        fh.write(f"Birim: |fark| / sınıf-içi birleşik SS (Ath Set A: {len(pos_df)} poz, {len(neg_df)} neg).\n")
        fh.write(f"B alt kümesi: {len(sub_ids)} pozitif, medyan uzunluk {sub_len_med:.0f} nt, motif {a.motif_len}-mer.\n\n")
        fh.write(f"- **Referans çizgi 1 (A, eşleştirilmemiş negatif):** ortalama {ref['ortalama_SD']:.3f} SD, "
                 f"en büyük {ref['en_büyük_SD']:.3f} SD\n")
        fh.write(f"- **Referans çizgi 2 (A2, eşleştirilmiş negatif):** ortalama {ref2['ortalama_SD']:.3f} SD, "
                 f"en büyük {ref2['en_büyük_SD']:.3f} SD\n")
        fh.write(f"- **Tür etkisi (C):** ortalama {spc['ortalama_SD']:.3f} SD, en büyük {spc['en_büyük_SD']:.3f} SD "
                 f"(= sınıf etkisinin {spc['ortalama_SD'] / ref['ortalama_SD']:.1f} katı)\n\n")
        fh.write("| kopya | kapsam | ortalama SD | en büyük SD | A'nın katı | A2'nin katı |\n")
        fh.write("|---|---|---|---|---|---|\n")
        for _, r in dose.iterrows():
            fh.write(f"| {r['kopya']} | %{r['kapsam']*100:.1f} | {r['ortalama_SD']:.3f} | "
                     f"{r['en_büyük_SD']:.3f} | {r['ortalama_SD'] / ref['ortalama_SD']:.2f}× | "
                     f"{r['ortalama_SD'] / ref2['ortalama_SD']:.2f}× |\n")
        fh.write(f"\nTam tablo (3-mer dahil): `results/validation/v_motif_scale.csv`\n")

    pd.set_option("display.width", 250)
    print(T.to_string(index=False))
    print(f"\nKaydedildi: {csv}, {os.path.join(OUT_DIR, 'v_motif_scale.md')}")


if __name__ == "__main__":
    main()
