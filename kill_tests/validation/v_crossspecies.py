"""
v_crossspecies.py — Türler arası doğrulama V5/V6/V7, ön-kayıt docs/CROSS_SPECIES_VALIDATION.md
(Değişiklik 12 dahil) ile birebir. Bu betik hiçbir eşiği ayarlamaz ve hiçbir kriteri seçmez.

V5 (kalibrasyon eğrisi, Değişiklik 12): her koşulda iki şey ölçülür —
  (a) kompozisyon kayması: |ort(koşul) − ort(taban)| / sınıf-içi birleşik SS, Ath Set A paydası,
      v_motif_scale.py ile AYNI birim (Dinük(16) birincil);
  (b) artış = Konum(koşul) − Konum(taban), dizi düzeyinde eşleştirilmiş bootstrap ile.
  V5a doz-yanıt : kopya ∈ {1,2,4,8,16} × f ∈ {0,10; 0,25; 0,50}, fx_common.planted_map, tohum 11.
  V5b spike     : sorgunun f kadarı, dinükleotid-karıştırılmış Ath pozitifleriyle değiştirilir
                  (fx_common.shuffled_map, tohum 7), uzunluk ±%15 eşlenir.
V6 (özgüllük)   : fark = Konum(gerçek) − Konum(karıştırılmış), fx_common.shuffled_map, tohum 7.
V7 (tür paneli) : 7 tür, her biri ham ve normalize; ön-kayıt §5'teki sütunlar.

Konum ve FPR/Sens tanımı score_fasta_kmer.py'den DEĞİŞTİRİLMEDEN alınır (row(), OOF
StratifiedGroupKFold(5, random_state=42)). Yeni metrik yazılmamıştır.

Belirlenimcilik: tüm tohumlar sabit; küme üzerinde RNG ile gezilmez (sorted, Değişiklik 10).
İki PYTHONHASHSEED ile koşu birebir aynı çıktı vermelidir.

Sessiz atlama yoktur: eksik dosya, bulunamayan tür, kısa dizi yüzünden yerleştirilemeyen koşul
ve uzunluk toleransına girmeyen dizi SAYIYLA raporlanır; eksik girdide çıkış kodu sıfırdan farklıdır.

Çalıştırma
  python kill_tests/validation/v_crossspecies.py --fetch [--release auto|60]
  python kill_tests/validation/v_crossspecies.py --species helianthus --v5 --v6
  python kill_tests/validation/v_crossspecies.py --panel
  python kill_tests/validation/v_crossspecies.py --smoke          # yerel duman testi
Çıktı
  results/validation/crossspecies_{v5,v6,v7}_raw.csv  (--smoke ile *_smoke.csv, smoke=True)
  results/validation/CROSS_SPECIES_SUMMARY.md
  results/validation/PROVENANCE.csv
  results/validation/.crossspecies_state.json          (kaldığı yerden devam)
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
import random
import re
import sys
import time
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import _common as C  # noqa: E402  (repo kökünü sys.path'e ekler, cwd'yi köke alır)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.model_selection import StratifiedGroupKFold  # noqa: E402

import fx_common as FX  # noqa: E402
import run_cross_benchmark_rf_svm as R  # noqa: E402
import score_fasta_kmer as S  # noqa: E402

OUT = os.path.join(C.ROOT, "results", "validation")
PANEL_DIR = os.path.join(C.ROOT, "data", "panel")
STATE = os.path.join(OUT, ".crossspecies_state.json")
PROV = os.path.join(OUT, "PROVENANCE.csv")
FTP = "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants"
UA = "plant_ncrna_core/0.4 (academic validation; contact via GitHub yasar-gokalp/plant_ncrna_core)"

# Ön-kayıt §5 paneli. anahtar -> (Ensembl Plants dizin adı, Türkçe ad)
# anahtar -> (binom ad, yedek dizin adı, Türkçe ad). Dizin adı release'e göre DEĞİŞİR
# (release-63'te domates `solanum_lycopersicum_gca000188115v5cm`), bu yüzden gerçek ad
# species_EnsemblPlants.txt'ten çözülür; yedek yalnız o dosya okunamazsa kullanılır.
SPECIES = {
    "helianthus": ("Helianthus annuus", "helianthus_annuus", "ayçiçeği"),
    "oryza": ("Oryza sativa", "oryza_sativa", "pirinç"),
    "zea": ("Zea mays", "zea_mays", "mısır"),
    "solanum": ("Solanum lycopersicum", "solanum_lycopersicum", "domates"),
    "capsicum": ("Capsicum annuum", "capsicum_annuum", "biber"),
    "glycine": ("Glycine max", "glycine_max", "soya"),
    "populus": ("Populus trichocarpa", "populus_trichocarpa", "kavak"),
}
_ENS_DIRS = {}          # release -> {binom: dizin}


class SpeciesUnavailable(Exception):
    """Tür Ensembl Plants'ta yok ya da ncRNA seti yok (ön-kayıt §5: adıyla ve gerekçesiyle çıkarılır)."""
MODELS = {"len+GC RF": "len+GC", "Dinük RF": "Dinük(16)", "3-mer SVM": "3-mer(64)", "3-mer RF": "3-mer(64)"}
PRIMARY_MODEL = "Dinük RF"
PRIMARY_SPACE = "Dinük(16)"
# Değişiklik 13 madde 3: dinükleotid-korumalı karıştırma dinükleotid frekansını ve GC'yi BİREBİR
# korur, bu yüzden len+GC RF ve Dinük RF için V6 farkı tanım gereği sıfırdır ve yorumlanmaz.
V6_INTERPRETABLE = ("3-mer SVM", "3-mer RF")

MIN_LEN = 200
MIN_SEQS = 500          # ön-kayıt §5: 200 nt üstü 500 dizinin altındaysa tür panelden çıkar
BG_N = 2000             # ön-kayıt §2: arka plan 2000 dizi, tohum 0
BG_SEED = 0
MOTIF_SEED = 11
SHUFFLE_SEED = 7
BOOT = 2000
COPIES = (1, 2, 4, 8, 16)
FRACS = (0.10, 0.25, 0.50)
TOL_LEN = 0.15          # ön-kayıt Değişiklik 12: V5b uzunluk eşleme toleransı


# ----------------------------------------------------------------- yardımcılar
def die(msg):
    raise SystemExit(f"HATA: {msg}")


def phseed():
    """Satırın hangi PYTHONHASHSEED ile üretildiği; §2 belirlenimcilik kontrolü iki koşuyu
    ancak bu sütunla ayırt edebilir."""
    return os.environ.get("PYTHONHASHSEED", "(ayarsız)")


def stamp():
    """Damga tek kaynaktan: _common.git_stamp (izlenmeyen .py de yakalanır)."""
    return C.git_stamp()


def leak_mask_cached(key, base_seqs, sc, use_cache=True):
    """R.leaked_mask iki kez çağrılır (tüm pozitifler + Ath) ve sorgu x eğitim çiftlerinin hepsinde
    k-mer kümesi kesişimi yapar; maliyet mod ve PYTHONHASHSEED'den bağımsızdır.
    Sonuç yalnız dizilere bağlı: RNG yok, küme sıralamasından etkilenmez (max değişmez).
    Bu yüzden diske önbelleklenir ve ikinci mod ile ikinci seed koşusunda yeniden hesaplanmaz.
    --no-cache ile zorla yeniden hesaplanır."""
    h = hashlib.sha256()
    for x in base_seqs:
        h.update(x.encode()); h.update(b"\x00")
    h.update(b"|TRAIN|")
    for x in list(sc.all_pos_seqs) + list(sc.ath_seqs):
        h.update(x.encode()); h.update(b"\x00")
    cdir = C.CACHE          # PNC_CACHE_DIR varsa scratch; repo icine yazmaz (_common.py ile ayni)
    os.makedirs(cdir, exist_ok=True)
    cpath = os.path.join(cdir, f"leak_{key}_{h.hexdigest()[:16]}.npy")
    if use_cache and os.path.exists(cpath):
        m = np.load(cpath)
        if len(m) == len(base_seqs):
            print(f"  sızıntı maskesi önbellekten: {os.path.basename(cpath)}", flush=True)
            return m
        print(f"  UYARI önbellek boyu uyuşmadı ({len(m)} != {len(base_seqs)}), yeniden hesaplanıyor",
              flush=True)
    print(f"  sızıntı maskesi hesaplanıyor ({len(base_seqs)} sorgu x "
          f"{len(sc.all_pos_seqs) + len(sc.ath_seqs)} eğitim dizisi)...", flush=True)
    t0 = time.time()
    m = R.leaked_mask(base_seqs, sc.all_pos_seqs) | R.leaked_mask(base_seqs, sc.ath_seqs)
    print(f"  sızıntı maskesi bitti: {time.time() - t0:.0f} s", flush=True)
    np.save(cpath, m)
    return m


def verify_determinism(paths):
    """Ön-kayıt §2: iki PYTHONHASHSEED ile koşulan satırlar birebir aynı olmalı.
    `phs` sütununa göre blokları ayırır ve tam eşitlik arar. Çıkış kodu uyuşmazlıkta sıfırdan farklı."""
    key_cols = ("tür", "koşul", "test", "kopya", "f_hedef", "model")
    bad = False
    for path in paths:
        if not os.path.exists(path):
            continue
        t = pd.read_csv(path)
        if "phs" not in t.columns:
            die(f"{path}: 'phs' sütunu yok; bu dosya PYTHONHASHSEED kaydı olmadan üretilmiş. "
                f"Silin ve koşuyu baştan yapın.")
        seeds = sorted(t["phs"].astype(str).unique())
        if len(seeds) < 2:
            print(f"{os.path.basename(path)}: tek PYTHONHASHSEED ({seeds}) — karşılaştırma yapılamaz.")
            bad = True
            continue
        commits = sorted(t["commit"].astype(str).unique())
        if len(commits) > 1:
            print(f"{os.path.basename(path)}: UYARI farklı commit damgaları {commits}; "
                  f"koşular aynı koddan değil.")
        key = [c for c in key_cols if c in t.columns]
        blocks = {}
        for sd in seeds:
            b = t[t["phs"].astype(str) == sd].drop(columns=["phs", "commit"])
            blocks[sd] = b.sort_values(key).reset_index(drop=True)
        base = blocks[seeds[0]]
        for sd in seeds[1:]:
            b = blocks[sd]
            if base.shape != b.shape:
                print(f"{os.path.basename(path)}: KALDI — {seeds[0]} {base.shape} satır, {sd} {b.shape}")
                bad = True
                continue
            if base.equals(b):
                print(f"{os.path.basename(path)}: GEÇTİ — {seeds[0]} ve {sd} birebir aynı "
                      f"({len(base)} satır)")
            else:
                ne = (base != b) & ~(base.isna() & b.isna())
                cols = [c for c in base.columns if ne[c].any()]
                print(f"{os.path.basename(path)}: KALDI — {seeds[0]} ve {sd} farklı; "
                      f"ayrışan sütunlar: {cols}")
                bad = True
    if bad:
        raise SystemExit(1)
    print("Belirlenimcilik doğrulandı (ön-kayıt §2).")


def tag_prefix(smoke):
    return "smoke|" if smoke else ""


def load_state():
    if os.path.exists(STATE):
        with open(STATE) as fh:
            return json.load(fh)
    return {"done": []}


def save_state(st):
    os.makedirs(OUT, exist_ok=True)
    with open(STATE, "w") as fh:
        json.dump(st, fh, indent=1, ensure_ascii=False)


def append_rows(path, rows):
    """Satırları ekler; mevcut başlıkla sütun kümesi uyuşmuyorsa NET HATA verir.

    Eski hali başlığı doğrulamadan eklerdi: betiğe yeni bir sütun eklendiğinde eski bir CSV'ye
    eklenen satırlar başlıktan fazla alan taşıyor ve dosya sessizce bozuluyordu (başlık N alan,
    satırlar N+1 alan). Sessiz bozulma yasak."""
    if not rows:
        return
    df = pd.DataFrame(rows)
    if os.path.exists(path):
        with open(path) as fh:
            head = fh.readline().rstrip("\n")
        old_cols = next(csv.reader([head])) if head else []
        if list(df.columns) != old_cols:
            eksik = [c for c in old_cols if c not in df.columns]
            fazla = [c for c in df.columns if c not in old_cols]
            die(f"{path}: sütunlar mevcut başlıkla uyuşmuyor, ekleme dosyayı bozardı.\n"
                f"  dosyada olup yenide olmayan: {eksik or '(yok)'}\n"
                f"  yenide olup dosyada olmayan: {fazla or '(yok)'}\n"
                f"  Çözüm: dosyayı silin ya da taşıyın, koşuyu baştan yapın.")
    df.to_csv(path, mode="a", header=not os.path.exists(path), index=False)


def ncrna_path(key):
    return os.path.join(PANEL_DIR, key, f"{key}_ncrna.fa")


def bg_path(key):
    return os.path.join(PANEL_DIR, key, f"{key}_bg{BG_N}.fa")


# ----------------------------------------------------------------- indirme
def http_get(url, binary=False, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    return data if binary else data.decode("utf-8", "replace")


def resolve_release(spec):
    """'auto' -> FTP kökündeki en yüksek release-NN. Çözümlenen gerçek numara döner ('current' yazılmaz)."""
    if spec and spec != "auto":
        n = re.sub(r"^release-", "", str(spec))
        if not n.isdigit():
            die(f"--release sayı ya da 'auto' olmalı, '{spec}' verildi.")
        return int(n)
    try:
        html = http_get(FTP + "/")
    except Exception as e:
        die(f"Ensembl Plants dizini okunamadı: {FTP}/ ({type(e).__name__}: {e}). "
            f"--release <numara> ile elle verin.")
    nums = sorted({int(m) for m in re.findall(r"release-(\d+)", html)})
    if not nums:
        die(f"{FTP}/ içinde 'release-NN' bulunamadı; dizin yapısı değişmiş olabilir "
            f"(Ensembl 2026 platform geçişi). --release <numara> ile elle verin.")
    return nums[-1]


def resolve_ens_dir(release, key):
    """Dizin adını release'in species_EnsemblPlants.txt dosyasından çözer; okunamazsa yedeğe düşer."""
    binom, fallback, tr = SPECIES[key]
    if release not in _ENS_DIRS:
        try:
            txt = http_get(f"{FTP}/release-{release}/species_EnsemblPlants.txt", timeout=120)
            m = {}
            for ln in txt.splitlines():
                f = ln.split("\t")
                if len(f) >= 2 and f[0] and not f[0].startswith("#"):
                    m[f[0].strip()] = f[1].strip()
            _ENS_DIRS[release] = m
        except Exception as e:
            print(f"  UYARI tür listesi okunamadı ({type(e).__name__}: {e}); yedek dizin adları kullanılacak.")
            _ENS_DIRS[release] = {}
    m = _ENS_DIRS[release]
    if binom in m:
        return m[binom]
    hits = sorted({d for n, d in m.items() if n == binom or n.startswith(binom + " ")})
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        raise SpeciesUnavailable(f"release-{release} tür listesinde '{binom}' için birden çok dizin: {hits}")
    if m:
        raise SpeciesUnavailable(f"release-{release} tür listesinde '{binom}' yok")
    return fallback


def find_remote_file(release, ens_dir, kind, suffix):
    """Dosya adını dizinin CHECKSUMS dosyasından çözer; bulamazsa HTML indeksine düşer."""
    base = f"{FTP}/release-{release}/fasta/{ens_dir}/{kind}"
    try:
        txt = http_get(base + "/CHECKSUMS")
        names = [ln.split()[-1] for ln in txt.splitlines() if ln.strip()]
    except Exception:
        try:
            names = re.findall(r'href="([^"?/][^"]*\.fa\.gz)"', http_get(base + "/"))
        except Exception as e:
            raise SpeciesUnavailable(
                f"{ens_dir}/{kind} dizini okunamadı ({type(e).__name__}: {e}); "
                f"bu derlemede {kind} FASTA'sı yok görünüyor") from None
    hits = sorted(n for n in names if n.endswith(suffix) and "abinitio" not in n)
    if not hits:
        raise SpeciesUnavailable(f"{ens_dir}/{kind}: '{suffix}' ile biten dosya yok "
                                 f"(görülen: {names[:5]})")
    return base + "/" + hits[0], hits[0]


def _stream_download(url, dest, resume):
    import shutil
    have = os.path.getsize(dest) if (resume and os.path.exists(dest)) else 0
    headers = {"User-Agent": UA}
    if have:
        headers["Range"] = f"bytes={have}-"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=300) as r:
        mode = "ab" if (have and getattr(r, "status", 200) == 206) else "wb"
        with open(dest, mode) as fh:
            shutil.copyfileobj(r, fh, 1024 * 1024)
    return os.path.getsize(dest)


def gunzip_to(src_gz, dest_fa):
    """gz'yi akıtarak açar; kesik veride hata verir. Açılmış baytları döner."""
    import gzip
    import shutil
    with gzip.open(src_gz, "rb") as fin, open(dest_fa, "wb") as fout:
        shutil.copyfileobj(fin, fout, 1024 * 1024)
    return os.path.getsize(dest_fa)


def download_and_unpack(url, gz, dest_fa, tries=3):
    """İndirir VE açar; bütünlük kontrolü (gzip akıtma) denemenin İÇİNDE.
    Kopmada önce Range ile devam denenir; gzip bozuksa dosya silinip baştan indirilir —
    kesik bir kalıntıya Range ile eklemek bozuk dosya üretir, bu yüzden ayrımı kod yapar."""
    last = None
    for k in range(1, tries + 1):
        try:
            nbytes = _stream_download(url, gz, resume=(k > 1 and last is not None
                                                       and not isinstance(last, (EOFError, OSError))))
            gunzip_to(gz, dest_fa)                 # bütünlük kontrolü burada
            return nbytes
        except Exception as e:
            last = e
            got = os.path.getsize(gz) if os.path.exists(gz) else 0
            print(f"    deneme {k}/{tries} başarısız ({type(e).__name__}: {e}); {got} bayt", flush=True)
            if isinstance(e, (EOFError, OSError)) and os.path.exists(gz):
                os.remove(gz)                      # bozuk arşiv: baştan indir
                print("    bozuk arşiv silindi, baştan indirilecek", flush=True)
    raise SpeciesUnavailable(f"{url}: {tries} denemede indirilemedi ({type(last).__name__}: {last})")


def fetch_species(key, release, prov_rows):
    """Bir türün ncRNA ve cDNA setini indirir. Tür ya da set yoksa SpeciesUnavailable yükseltir;
    bu, ön-kayıt §5'in 'adıyla ve gerekçesiyle panelden çıkarılır' durumudur."""
    binom, _fallback, tr = SPECIES[key]
    ens_dir = resolve_ens_dir(release, key)
    d = os.path.join(PANEL_DIR, key)
    os.makedirs(d, exist_ok=True)
    for kind, suffix, dest in (("ncrna", "ncrna.fa.gz", ncrna_path(key)),
                               ("cdna", "cdna.all.fa.gz", None)):
        url, name = find_remote_file(release, ens_dir, kind, suffix)
        gz = os.path.join(d, name)
        print(f"  [{tr}] {kind}: {url}", flush=True)
        tmp = os.path.join(d, "_cdna_tmp.fa")
        out_fa = dest if dest else tmp
        nbytes = download_and_unpack(url, gz, out_fa)
        with open(gz, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        prov_rows.append({"tür": key, "ensembl_dizin": ens_dir, "sürüm": f"release-{release}",
                          "tip": kind, "url": url, "dosya": name, "bayt": nbytes,
                          "sha256": sha, "tarih": datetime.date.today().isoformat()})
        if not dest:                               # cDNA: 2000 dizilik arka plan, tam dosya silinir
            seqs = R.read_fasta(tmp)
            ids = sorted(seqs)
            if len(ids) < BG_N:
                os.remove(tmp); os.remove(gz)
                raise SpeciesUnavailable(f"cDNA'da {len(ids)} dizi var, arka plan için {BG_N} gerekli")
            pick = np.random.default_rng(BG_SEED).choice(len(ids), BG_N, replace=False)
            with open(bg_path(key), "w") as fh:
                for i in sorted(pick):
                    fh.write(f">{ids[i]}\n{seqs[ids[i]]}\n")
            os.remove(tmp)
        os.remove(gz)
    print(f"  [{tr}] bitti: {ncrna_path(key)}, {bg_path(key)}", flush=True)


def do_fetch(keys, release_spec):
    """Her türü ayrı dener: biri yoksa diğerleri yine iner. Eksikler sonunda ADIYLA ve GEREKÇESİYLE
    listelenir ve çıkış kodu sıfırdan farklı olur (sessiz eksik yok)."""
    release = resolve_release(release_spec)
    print(f"Ensembl Plants release-{release} (çözümlendi: '{release_spec}')")
    prov_rows, failed = [], []
    for k in keys:
        try:
            fetch_species(k, release, prov_rows)
        except SpeciesUnavailable as e:
            tr = SPECIES[k][2]
            print(f"  [{tr}] ALINAMADI: {e}", flush=True)
            failed.append((k, tr, str(e)))
    os.makedirs(OUT, exist_ok=True)
    append_rows(PROV, prov_rows)
    print(f"\nKaynak kaydı: {PROV}")
    if failed:
        print("\nAlınamayan türler (ön-kayıt §5: panelden adıyla ve gerekçesiyle çıkarılır):")
        for k, tr, why in failed:
            print(f"  - {tr} ({k}): {why}")
        raise SystemExit(1)


# ----------------------------------------------------------------- skorlayıcı
class Scorer:
    """Set A Ath üzerinde dört modeli BİR KEZ eğitir; OOF'tan FPR/Sens çıkarır.
    Modeller ve OOF sorgudan bağımsızdır, bu yüzden koşullar yalnız featurize+predict maliyetindedir."""

    def __init__(self, normalize):
        A = R.load_set_A()
        Aa = A[(A["species"] == "Arabidopsis thaliana").values].reset_index(drop=True)
        if Aa.empty:
            die("Set A'da Arabidopsis thaliana satırı yok.")
        self.ya, self.ga = Aa["label"].values, Aa["group"].values
        self.ath_pos_seqs = list(Aa.loc[self.ya == 1, "seq"])
        self.all_pos_seqs = A.loc[A["label"] == 1, "seq"]
        self.ath_seqs = Aa["seq"]
        FA = S.feats(Aa["seq"])
        self.normalize = normalize
        if normalize:
            bgp = os.path.join(R.REFSEQ_DIR, "refseq_ath", "bg_2000.fa")
            if not os.path.exists(bgp):
                die(f"normalize için eğitim arka planı yok: {bgp}")
            FA = S.normalize(FA, S.feats(list(R.read_fasta(bgp).values())))
        self.FA = FA
        # sınıf-içi birleşik SS (kompozisyon kayması birimi; v_motif_scale.py ile aynı tanım)
        Xp, Xn = S.feats(Aa.loc[self.ya == 1, "seq"]), S.feats(Aa.loc[self.ya == 0, "seq"])
        n1, n0 = int((self.ya == 1).sum()), int((self.ya == 0).sum())
        v = ((n1-1)*Xp[PRIMARY_SPACE].var(0, ddof=1) + (n0-1)*Xn[PRIMARY_SPACE].var(0, ddof=1))/(n1+n0-2)
        sd = np.sqrt(v)
        self.sd_pooled = np.where(sd < 1e-12, np.nan, sd)
        self.fit = {}
        self.fpr = {}
        self.sens = {}
        for name, feat in MODELS.items():
            X = FA[feat]
            oof = np.zeros(len(self.ya))
            for tr, te in StratifiedGroupKFold(5, shuffle=True, random_state=42).split(X, self.ya, self.ga):
                oof[te] = R.score(S.make(name).fit(X[tr], self.ya[tr]), X[te])
            self.fpr[name] = float(S.called(name, oof[self.ya == 0]).mean())
            self.sens[name] = float(S.called(name, oof[self.ya == 1]).mean())
            self.fit[name] = S.make(name).fit(X, self.ya)

    def denom(self, name):
        d = self.sens[name] - self.fpr[name]
        return d if d > 0.05 else np.nan        # row() ile aynı kural

    def calls(self, seq_list, qbg_feats=None):
        F = S.feats(seq_list)
        Fn = S.normalize(F, qbg_feats) if self.normalize else F
        return {n: S.called(n, R.score(self.fit[n], Fn[MODELS[n]])) for n in MODELS}, F


# ----------------------------------------------------------------- koşullar
def eligible_for_copies(seqs, ids, copies, motif_len=10):
    """planted_map'in yuva geometrisi: yeterli yuvası olmayan dizi motif alamaz."""
    out = []
    for t in ids:
        L = len(seqs[t])
        a = (L - FX.L_MAX) // 2 if L > FX.L_MAX else 0
        b = a + min(L, FX.L_MAX)
        if len(np.arange(a, max(a + 1, b - motif_len), motif_len * 2)) >= copies:
            out.append(t)
    return out


def plant(seqs, ids, frac, copies):
    """V5a: hedef sayı = round(frac*N); yalnız yuvası yeten dizilere yerleştirilir.
    Gerçekleşen oran ve yerleştirilemeyen sayı döner (sessiz atlama yok)."""
    elig = eligible_for_copies(seqs, ids, copies)
    want = int(round(frac * len(ids)))
    if not elig:
        return None, 0.0, len(ids), None
    frac_eff = min(1.0, want / len(elig))
    out, motif, chosen = FX.planted_map(seqs, elig, frac_eff, motif_len=10, copies=copies, seed=MOTIF_SEED)
    return out, len(chosen) / len(ids), len(ids) - len(elig), motif


def spike(seqs, ids, frac, ath_pos_seqs):
    """V5b (Değişiklik 13): sorgunun frac kadarı, dinükleotid-karıştırılmış Ath pozitifleriyle
    değiştirilir. Her ikame için kaynak pozitif BAĞIMSIZ karıştırılır (fx_common.dinuc_shuffle,
    tohum 7'den türetilmiş) ve sorgu dizisinin uzunluğuna KIRPILIR.
    Kırpma uzunluk eşleme ihtiyacını kaldırır; bağımsız karıştırma birebir yinelenen kopyaları
    kaldırır. Kırpma kompozisyonu yaklaşık korur (tam karıştırmanın bir öneki), tam korumaz."""
    pos = sorted(ath_pos_seqs)
    plens = np.array([len(x) for x in pos])
    rng = np.random.default_rng(SHUFFLE_SEED)
    want = int(round(frac * len(ids)))
    target = sorted(rng.choice(sorted(ids), min(want, len(ids)), replace=False).tolist())
    out, used, too_short = dict(seqs), [], 0
    for i, t in enumerate(target):
        L = len(seqs[t])
        cand = np.where(plens >= L)[0]          # kırpabilmek için kaynak >= hedef olmalı
        if len(cand) == 0:
            too_short += 1                       # sorgu dizisi her Ath pozitifinden uzun
            continue
        j = int(cand[i % len(cand)])             # belirlenimci döngüsel seçim
        sh = FX.dinuc_shuffle(pos[j], random.Random(SHUFFLE_SEED * 1000 + i))
        out[t] = sh[:L]
        used.append(j)
    planted = len(target) - too_short
    n_dup = planted - len({out[t] for t in target if len(out[t]) == len(seqs[t]) and out[t] != seqs[t]})
    return out, planted / len(ids), too_short, len(set(used)), max(n_dup, 0)


def paired_increment(c_cond, c_base, denom, reps, seed):
    """artış = (oran_koşul − oran_taban)/(Sens−FPR); dizi düzeyinde eşleştirilmiş bootstrap."""
    d = c_cond.astype(float) - c_base.astype(float)
    if np.isnan(denom) or len(d) == 0:
        return np.nan, np.nan, np.nan
    obs = d.mean() / denom
    rng = np.random.default_rng(seed)
    n = len(d)
    bs = np.empty(reps)
    for i in range(reps):
        bs[i] = d[rng.integers(0, n, n)].mean() / denom
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return float(obs), float(lo), float(hi)


def comp_shift(F_cond, F_base, sd):
    z = np.abs(F_cond[PRIMARY_SPACE].mean(0) - F_base[PRIMARY_SPACE].mean(0)) / sd
    return float(np.nanmean(z)), float(np.nanmax(z))


# ----------------------------------------------------------------- tür koşusu
def run_species(key, sc, args, st, rows_v5, rows_v6, rows_v7, smoke):
    tr = SPECIES[key][2]
    fa = ncrna_path(key)
    if not os.path.exists(fa):
        # PROVENANCE kaydı varsa dosya olmalı -> gerçek hata. Kaydı yoksa tür hiç indirilememiştir
        # -> ön-kayıt §5: adıyla ve gerekçesiyle panelden çıkarılır, koşu durmaz.
        fetched = False
        if os.path.exists(PROV):
            try:
                pv = pd.read_csv(PROV)
                fetched = bool((pv["tür"].astype(str) == key).any())
            except Exception:
                fetched = False
        if fetched:
            # data/panel/ .gitignore'dadır, PROVENANCE.csv ise commit'lidir: TEMİZ BİR KLONDA bu
            # durum normaldir ve tek yapılması gereken --fetch koşmaktır. Dosyanın silinmiş olması
            # ikinci olasılıktır; ikisini de yaz, yoksa temiz klon "veri silinmiş" gibi görünür.
            die(f"{tr}: PROVENANCE.csv bu türü indirilmiş gösteriyor ama ncRNA FASTA'sı yok: {fa}.\n"
                f"      Temiz bir klonda bu normaldir: data/panel/ git'e girmez. Önce indirin:\n"
                f"          python kill_tests/validation/v_crossspecies.py --fetch --species {key}\n"
                f"      Daha önce indirdiyseniz dosya silinmiş ya da taşınmış olabilir.")
        print(f"[{tr}] PANELDEN ÇIKARILDI: ncRNA seti indirilemedi "
              f"(Ensembl Plants release'inde yok ya da --fetch başarısız oldu).", flush=True)
        rows_v7.append({"tür": tr,
                        "durum": "panelden çıkarıldı: ncRNA seti Ensembl Plants'ta yok ya da indirilemedi",
                        "model": "", "koşul": "", "commit": stamp(), "phs": phseed(), "smoke": smoke})
        return
    q = {t: s for t, s in R.read_fasta(fa).items() if len(s) >= MIN_LEN}
    if len(q) < MIN_SEQS:
        print(f"[{tr}] PANELDEN ÇIKARILDI: {MIN_LEN} nt üstü {len(q)} dizi (< {MIN_SEQS}).", flush=True)
        rows_v7.append({"tür": tr, "durum": f"panelden çıkarıldı: {len(q)} dizi < {MIN_SEQS}",
                        "model": "", "koşul": "", "commit": stamp(), "phs": phseed(), "smoke": smoke})
        return
    ids = sorted(q)
    if smoke and len(ids) > 300:
        ids = [ids[i] for i in sorted(np.random.default_rng(0).choice(len(ids), 300, replace=False))]
        q = {t: q[t] for t in ids}

    qbg = None
    if sc.normalize:
        bp = bg_path(key)
        if not os.path.exists(bp):
            die(f"{tr}: normalize için arka plan yok: {bp}. --fetch koşun.")
        bgs = list(R.read_fasta(bp).values())
        n_short_bg = sum(1 for x in bgs if len(x) < MIN_LEN)
        print(f"[{tr}] arka plan {len(bgs)} dizi, {n_short_bg} tanesi < {MIN_LEN} nt "
              f"(ön-kayıt §2 arka plana uzunluk sınırı koymuyor)", flush=True)
        qbg = S.feats(bgs)

    base_seqs = [q[t] for t in ids]
    base_calls, F_base = sc.calls(base_seqs, qbg)

    # keep / mm / GC çeyrekleri DOKUNULMAMIŞ sorgudan bir kez (karar 1) — tüm koşullarda sabit
    known = leak_mask_cached(key, base_seqs, sc, use_cache=not args.no_cache)
    keep = ~known
    if keep.sum() == 0:
        die(f"{tr}: tüm sorgu dizileri eğitim setiyle örtüşüyor; karşılaştırılacak dizi kalmadı.")
    mm = S.matched_mask(F_base["len+GC"], S.lengc(sc.ath_pos_seqs)) & keep
    gcq = pd.qcut(F_base["len+GC"][:, 1], 4, labels=False, duplicates="drop")
    mode = "normalize" if sc.normalize else "ham"
    print(f"[{tr}/{mode}] {len(ids)} dizi | örtüşen {int(known.sum())} | eşlenmiş {int(mm.sum())}", flush=True)

    # ---- V7 betimleyici satırlar (ön-kayıt §5 sütunları)
    for n in MODELS:
        c = base_calls[n]
        rows_v7.append({
            "tür": tr, "durum": "ok", "model": n, "koşul": mode,
            "Konum": (c[keep].mean() - sc.fpr[n]) / sc.denom(n) if not np.isnan(sc.denom(n)) else np.nan,
            "çağrı_oranı": float(c[keep].mean()),
            "eşlenmiş_çağrı_oranı": float(c[mm].mean()) if mm.sum() else np.nan,
            "GC_Q1": float(c[keep & (gcq == 0)].mean()), "GC_Q4": float(c[keep & (gcq == gcq.max())].mean()),
            "örtüşen_dizi": int(known.sum()), "dizi_sayısı": len(ids),
            "medyan_uzunluk": float(np.median(F_base["len+GC"][:, 0])),
            "ortalama_GC": float(F_base["len+GC"][:, 1].mean()),
            "FPR": sc.fpr[n], "Sens": sc.sens[n], "commit": stamp(), "phs": phseed(), "smoke": smoke})

    reps = 200 if smoke else BOOT
    copies_list = (1, 16) if smoke else COPIES
    fracs = (0.50,) if smoke else FRACS

    # ---- V5a doz-yanıt
    if args.v5:
        for cp in copies_list:
            for f in fracs:
                tag = f"{tag_prefix(smoke)}v5a|{key}|{mode}|c{cp}|f{f}"
                if tag in st["done"]:
                    continue
                planted, f_real, n_short, motif = plant(q, ids, f, cp)
                if planted is None:
                    rows_v5.append({"tür": tr, "koşul": mode, "test": "V5a", "kopya": cp, "f_hedef": f,
                                    "f_gerçekleşen": 0.0, "yuvası_yetmeyen": n_short, "motif": "",
                                    "not": "hiçbir dizide yeterli yuva yok", "commit": stamp(), "phs": phseed(), "smoke": smoke})
                    st["done"].append(tag); save_state(st); continue
                cc, F_c = sc.calls([planted[t] for t in ids], qbg)
                sm, sx = comp_shift(F_c, F_base, sc.sd_pooled)
                for n in MODELS:
                    inc, lo, hi = paired_increment(cc[n][keep], base_calls[n][keep], sc.denom(n), reps,
                                                   seed=1000 + cp * 10 + int(f * 100))
                    rows_v5.append({"tür": tr, "koşul": mode, "test": "V5a", "kopya": cp, "f_hedef": f,
                                    "f_gerçekleşen": round(f_real, 4), "yuvası_yetmeyen": n_short,
                                    "motif": motif, "model": n, "kayma_ort_SD": round(sm, 4),
                                    "kayma_maks_SD": round(sx, 4), "artış": inc,
                                    "artış_mutlak": abs(inc) if not np.isnan(inc) else np.nan,
                                    "işaret": int(np.sign(inc)) if not np.isnan(inc) else 0,
                                    "alt": lo, "üst": hi,
                                    "tespit": bool(lo > 0) if not np.isnan(lo) else False,
                                    "commit": stamp(), "phs": phseed(), "smoke": smoke})
                st["done"].append(tag); save_state(st)
                pinc = next(r["artış"] for r in reversed(rows_v5) if r.get("model") == PRIMARY_MODEL)
                print(f"  V5a c={cp} f={f}: kayma {sm:.3f} SD | f_ger {f_real:.2f} | "
                      f"{PRIMARY_MODEL} artış {pinc:+.3f}", flush=True)

        # ---- V5b kompozisyon spike'ı
        for f in fracs:
            tag = f"{tag_prefix(smoke)}v5b|{key}|{mode}|f{f}"
            if tag in st["done"]:
                continue
            sp, f_real, unmatched, n_distinct, n_dup = spike(q, ids, f, sc.ath_pos_seqs)
            cc, F_c = sc.calls([sp[t] for t in ids], qbg)
            sm, sx = comp_shift(F_c, F_base, sc.sd_pooled)
            for n in MODELS:
                inc, lo, hi = paired_increment(cc[n][keep], base_calls[n][keep], sc.denom(n), reps,
                                               seed=2000 + int(f * 100))
                rows_v5.append({"tür": tr, "koşul": mode, "test": "V5b", "kopya": "", "f_hedef": f,
                                "f_gerçekleşen": round(f_real, 4), "kırpılamayan": unmatched,
                                "farklı_kaynak_pozitifi": n_distinct, "yinelenen_kopya": n_dup,
                                "model": n, "kayma_ort_SD": round(sm, 4), "kayma_maks_SD": round(sx, 4),
                                "artış": inc, "artış_mutlak": abs(inc) if not np.isnan(inc) else np.nan,
                                "işaret": int(np.sign(inc)) if not np.isnan(inc) else 0,
                                "alt": lo, "üst": hi,
                                "tespit": bool(lo > 0) if not np.isnan(lo) else False,
                                "commit": stamp(), "phs": phseed(), "smoke": smoke})
            st["done"].append(tag); save_state(st)
            print(f"  V5b f={f}: kayma {sm:.3f} SD | f_ger {f_real:.2f} | kırpılamayan {unmatched} | "
                  f"farklı kaynak {n_distinct} | yinelenen {n_dup}", flush=True)

    # ---- V6 özgüllük
    if args.v6:
        tag = f"{tag_prefix(smoke)}v6|{key}|{mode}"
        if tag not in st["done"]:
            sh = FX.shuffled_map(q, seed=SHUFFLE_SEED)
            cc, F_c = sc.calls([sh[t] for t in ids], qbg)
            sm, sx = comp_shift(F_c, F_base, sc.sd_pooled)
            for n in MODELS:
                # fark = Konum(gerçek) − Konum(karıştırılmış)
                inc, lo, hi = paired_increment(base_calls[n][keep], cc[n][keep], sc.denom(n), reps, seed=3000)
                rows_v6.append({"tür": tr, "koşul": mode, "model": n, "kayma_ort_SD": round(sm, 4),
                                "kayma_maks_SD": round(sx, 4), "fark": inc, "alt": lo, "üst": hi,
                                "kompozisyon_ötesi": bool(lo > 0) if not np.isnan(lo) else False,
                                "yorumlanır": n in V6_INTERPRETABLE,
                                "commit": stamp(), "phs": phseed(), "smoke": smoke})
            st["done"].append(tag); save_state(st)
            print(f"  V6: kayma {sm:.3f} SD (Dinük'te tanım gereği 0) | yorumlanan modeller:", flush=True)
            for n in V6_INTERPRETABLE:
                r = next(x for x in reversed(rows_v6) if x["model"] == n)
                print(f"    {n}: fark {r['fark']:+.3f} [{r['alt']:+.3f}, {r['üst']:+.3f}]", flush=True)


# ----------------------------------------------------------------- ana
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true", help="Ensembl Plants'tan panel verisini indir")
    ap.add_argument("--release", default="auto", help="auto (en yüksek release-NN) veya numara")
    ap.add_argument("--species", default=None,
                    help=f"tür ya da virgülle ayrılmış türler: {', '.join(SPECIES)}")
    ap.add_argument("--panel", action="store_true", help="V7: panelin tamamı, ham + normalize")
    ap.add_argument("--v5", action="store_true")
    ap.add_argument("--v6", action="store_true")
    ap.add_argument("--v7", action="store_true",
                    help="yalnız V7 betimleyici satırları (--panel bunu zaten kapsar); "
                         "tür alt kümesinde V7 koşmak için")
    ap.add_argument("--no-cache", action="store_true",
                    help="sızıntı maskesi önbelleğini yok say, yeniden hesapla")
    ap.add_argument("--modes", default=None,
                    help="ham | normalize | ham,normalize — hangi skorlama koşullarının koşulacağı. "
                         "Varsayılan: --panel için 'ham,normalize' (ön-kayıt §5), tekil tür ve "
                         "--smoke için 'ham'.")
    ap.add_argument("--smoke", action="store_true",
                    help="yerel duman testi: tek tür, 300 dizi, kopya {1,16}, f {0,50}, bootstrap 200, "
                         "normalize kapalı; çıktı *_smoke.csv ve smoke=True")
    ap.add_argument("--reset", action="store_true", help="ilerleme durumunu sıfırla")
    ap.add_argument("--verify-determinism", action="store_true",
                    help="mevcut CSV'leri phs sütununa göre karşılaştır (ön-kayıt §2); "
                         "uyuşmazlıkta sıfırdan farklı çıkış kodu")
    ap.add_argument("--no-resume", action="store_true",
                    help="mevcut ilerleme durumunu YOK SAY ve tüm koşulları yeniden koş (ön-kayıt §2 "
                         "belirlenimcilik kontrolü: iki PYTHONHASHSEED ile aynı koşullar koşulmalı). "
                         "Durum yine yazılır, böylece çökme halinde devam edilebilir.")
    a = ap.parse_args()

    os.makedirs(OUT, exist_ok=True)
    if a.verify_determinism:
        verify_determinism([os.path.join(OUT, f"crossspecies_{k}_raw.csv") for k in ("v5", "v6", "v7")])
        return
    if a.reset and os.path.exists(STATE):
        os.remove(STATE)

    keys = list(SPECIES) if (a.panel or (a.fetch and not a.species)) else None
    if a.species:
        want, seen = [], set()
        for sp in (x.strip() for x in a.species.split(",")):
            if not sp:
                continue
            if sp not in SPECIES:
                die(f"bilinmeyen tür '{sp}'. Panel: {', '.join(SPECIES)}")
            if sp not in seen:
                seen.add(sp); want.append(sp)
        if not want:
            die("--species boş verildi.")
        keys = want
    if a.smoke and not keys:
        keys = ["helianthus"]
    if a.fetch:
        do_fetch(keys or list(SPECIES), a.release)
        if not (a.v5 or a.v6 or a.v7 or a.panel):
            return
    if not keys:
        die("--species, --panel ya da --smoke verin.")
    if a.smoke:
        a.v5 = a.v6 = True
    if a.modes:
        want, seen = [], set()
        for m in (x.strip() for x in a.modes.split(",")):
            if not m:
                continue
            if m not in ("ham", "normalize"):
                die(f"--modes değeri 'ham' ya da 'normalize' olmalı, '{m}' verildi.")
            if m not in seen:
                seen.add(m); want.append(m)
        if not want:
            die("--modes boş verildi.")
        modes_sel = [m == "normalize" for m in want]
    else:
        modes_sel = [False, True] if a.panel else [False]
    if a.panel and not (a.v5 or a.v6):
        pass                                   # V7 yalnız betimleyici: V5/V6 istenmediyse koşmaz
    if not (a.v5 or a.v6 or a.v7 or a.panel):
        die("--v5, --v6, --v7 ya da --panel verin.")

    sfx = "_smoke" if a.smoke else ""
    p5 = os.path.join(OUT, f"crossspecies_v5_raw{sfx}.csv")
    p6 = os.path.join(OUT, f"crossspecies_v6_raw{sfx}.csv")
    p7 = os.path.join(OUT, f"crossspecies_v7_raw{sfx}.csv")
    st = {"done": []} if a.no_resume else load_state()
    if a.no_resume:
        save_state(st)
    modes = modes_sel
    print(f"commit {stamp()} | PYTHONHASHSEED={os.environ.get('PYTHONHASHSEED', '(ayarsız)')} | "
          f"türler: {', '.join(keys)} | "
          f"koşullar: {', '.join('normalize' if m else 'ham' for m in modes)}")

    for normalize in modes:
        sc = Scorer(normalize)
        for n in MODELS:
            if np.isnan(sc.denom(n)):
                print(f"  UYARI {n}: Sens−FPR = {sc.sens[n]-sc.fpr[n]:.3f} <= 0.05, Konum tanımsız "
                      f"(row() kuralı); artış bu modelde NaN raporlanır.", flush=True)
        r5, r6, r7 = [], [], []
        for k in keys:
            run_species(k, sc, a, st, r5, r6, r7, a.smoke)
        append_rows(p5, r5); append_rows(p6, r6); append_rows(p7, r7)

    print("\nKaydedildi: " + ", ".join(p for p in (p5, p6, p7) if os.path.exists(p)))
    print(f"İlerleme: {STATE} ({len(st['done'])} koşul tamam)")


if __name__ == "__main__":
    main()
