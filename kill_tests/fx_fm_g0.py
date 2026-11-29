"""
FX-FM G0 — teknik fizibilite (docs/kill_test_protocol.md, "Fizibilite testi 2"; koşmadan önce sabitlendi).
 (a) model yüklenir; T -> U sonrası saf ACGT dizilerde bilinmeyen token yok; 1000 nt pencere modelin token sınırına sığar
 (b) aynı pencereler iki kez gömüldüğünde en büyük mutlak fark < 1e-5
 (c) gereken tüm dizilerin gömme süresi 50 dizilik örnekten kestirilir; birincil model için <= 6 saat
 (d) hiçbir id sessizce düşmez; gömmelerde NaN/inf yok. ACGT dışı karakterler sayılıp raporlanır.
Hüküm yalnız birincil modele (PlantRNA-FM) göre; RNA-FM bilgi olarak kaydedilir.
Kullanım: python kill_tests/fx_fm_g0.py [--models plantrnafm,rnafm] [--n-sample 50] [--trust-remote-code]
"""
import argparse
import platform
import resource
import time

import _common as C
import fm_common as FM
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--models", default="plantrnafm,rnafm")
ap.add_argument("--n-sample", type=int, default=50)
ap.add_argument("--trust-remote-code", action="store_true")
a = ap.parse_args()

LIMIT_H = 6.0
TOL = 1e-5

need, seqs, info = FM.needed_sequences()
print("Gereken diziler:", ", ".join(f"{k} {v}" for k, v in info.items()), flush=True)
missing = [t for t, s in seqs.items() if not s]
assert not missing, f"dizisi boş id: {missing[:5]}"
d_ok = all(FM.key(s) in need for s in seqs.values())

rng = np.random.default_rng(0)
keys = sorted(need)
sample = [need[k] for k in rng.choice(keys, min(a.n_sample, len(keys)), replace=False)]
synthetic = ["".join(rng.choice(list("ACGT"), FM.WIN)) for _ in range(3)]
acgt_real = [s for s in sample if not set(s.upper()) - set("ACGT")][:5]


def peak_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1024 ** 3 if platform.system() == "Darwin" else r / 1024 ** 2


for name in a.models.split(","):
    label = FM.MODELS[name]
    print(f"\n===== {label} =====", flush=True)
    t0 = time.time()
    try:
        model = FM.load_model(name, trust_remote_code=a.trust_remote_code)
    except Exception as ex:  # yükleme hatası = G0(a) kaldı
        print(f"YÜKLENEMEDİ: {ex}", flush=True)
        C.record(f"FX-FM G0 Teknik ({label})", False, f"yüklenemedi: {type(ex).__name__}")
        continue
    print(f"yüklendi ({time.time() - t0:.0f} sn), boyut {model.dim}, token sınırı {model.max_tokens}", flush=True)

    # (a) tokenizer
    chk = [model.check(s[:FM.WIN]) for s in synthetic + acgt_real]
    n_unk = sum(c[1] for c in chk)
    per_nt = [(c[0] - c[2]) / min(len(s), FM.WIN) for c, s in zip(chk, synthetic + acgt_real)]
    fits = model.max_tokens is None or max(c[0] for c in chk) <= model.max_tokens
    nonacgt = [s for s in sample if set(s.upper()) - set("ACGT")]
    unk_nonacgt = sum(model.check(s[:FM.WIN])[1] for s in nonacgt)
    a_ok = n_unk == 0 and fits
    print(f"(a) ACGT dizilerde bilinmeyen token {n_unk}; token/nt {min(per_nt):.3f}–{max(per_nt):.3f}; "
          f"en uzun pencere {max(c[0] for c in chk)} token (sınır {model.max_tokens}) -> {'GEÇTİ' if a_ok else 'KALDI'}"
          f" | bilgi: örnekteki {len(nonacgt)} ACGT-dışı dizide {unk_nonacgt} bilinmeyen token", flush=True)
    if abs(np.mean(per_nt) - 1) > 0.01:
        FM._warn(f"tokenizer nükleotid başına 1 token üretmiyor (ortalama {np.mean(per_nt):.3f}); pencere 1000 nt "
                 "sabit kalır, yalnız token sınırı kontrol edilir")

    # (b) belirlenimcilik
    det = [s[:FM.WIN] for s in sample[:5]]
    e1, e2 = model.embed_windows(det), model.embed_windows(det)
    maxdiff = float(np.abs(e1 - e2).max())
    b_ok = maxdiff < TOL
    print(f"(b) iki gömme arasındaki en büyük fark {maxdiff:.2e} (tolerans {TOL:g}) -> {'GEÇTİ' if b_ok else 'KALDI'}",
          flush=True)

    # (c) süre
    n_win_sample = sum(len(FM.windows(s)) for s in sample)
    t0 = time.time()
    E = FM.embed_sequences(model, sample)
    dt = time.time() - t0
    est_h = dt / n_win_sample * info["pencere"] / 3600
    c_ok = est_h <= LIMIT_H
    print(f"(c) {len(sample)} dizi / {n_win_sample} pencere {dt:.0f} sn -> tümü ({info['pencere']} pencere) "
          f"tahmini {est_h:.2f} saat (sınır {LIMIT_H:g}); tepe bellek {peak_gb():.1f} GB -> "
          f"{'GEÇTİ' if c_ok else 'KALDI'}", flush=True)

    # (d) id ve sayısal bütünlük
    d_ok_m = d_ok and E.shape == (len(sample), model.dim) and bool(np.isfinite(E).all())
    print(f"(d) tüm id'lerin dizisi var ve anahtarlanmış: {d_ok}; gömme şekli {E.shape}, sonlu: "
          f"{bool(np.isfinite(E).all())} -> {'GEÇTİ' if d_ok_m else 'KALDI'}", flush=True)

    ok = a_ok and b_ok and c_ok and d_ok_m
    C.record(f"FX-FM G0 Teknik ({label})", ok,
             f"unk {n_unk}, sığıyor {fits}; fark {maxdiff:.1e}; tahmini {est_h:.2f} sa ({info['pencere']} pencere), "
             f"bellek {peak_gb():.1f} GB; id/sonlu {d_ok_m}")
    print(f"G0 ({label}): {'GEÇTİ' if ok else 'KALDI'}" + ("" if name == FM.PRIMARY else "  [bilgi, hükmü etkilemez]"),
          flush=True)
    del model
