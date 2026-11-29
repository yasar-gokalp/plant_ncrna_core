"""
FX-FM gömme önbelleği: gereken tüm dizilerin (gerçek, karıştırılmış, motifli) gömmelerini cache/fm_<model>.npz'ye yazar.
Kaldığı yerden devam eder (her 100 dizide bir kaydeder). Yalnız G0 geçtikten sonra çalıştır.
Kullanım: python kill_tests/fm_embed.py --model plantrnafm [--trust-remote-code]
"""
import argparse
import time

import fm_common as FM
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--model", default=FM.PRIMARY, choices=list(FM.MODELS))
ap.add_argument("--trust-remote-code", action="store_true")
ap.add_argument("--chunk", type=int, default=100)
a = ap.parse_args()

need, seqs, info = FM.needed_sequences()
cache = FM.load_cache(a.model)
todo = [k for k in sorted(need, key=lambda k: len(need[k])) if k not in cache]
print(f"{FM.MODELS[a.model]}: {len(need)} dizi, önbellekte {len(need) - len(todo)}, kalan {len(todo)}", flush=True)
if todo:
    model = FM.load_model(a.model, trust_remote_code=a.trust_remote_code)
    t0 = time.time()
    for i in range(0, len(todo), a.chunk):
        ks = todo[i:i + a.chunk]
        E = FM.embed_sequences(model, [need[k] for k in ks])
        assert np.isfinite(E).all(), "gömmede NaN/inf"
        cache.update(zip(ks, E))
        FM.save_cache(a.model, cache)
        done = i + len(ks)
        el = time.time() - t0
        print(f"  {done}/{len(todo)}  ({el / 60:.1f} dk, kalan ~{el / done * (len(todo) - done) / 60:.0f} dk)", flush=True)
missing = [k for k in need if k not in cache]
assert not missing, f"{len(missing)} dizinin gömmesi eksik"
print(f"Tamam: {FM.cache_path(a.model)} ({len(cache)} dizi)", flush=True)
