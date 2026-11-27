"""
A4 — Uç girdiler (protokol: Blok A).
Paylaşılan çekirdek (run_cross_benchmark_rf_svm.read_fasta -> features -> model skoru) şu girdilerle denenir.
Kriter: çökmez; her durum için AÇIK uyarı ya da hata; sessiz skor yok.
  - Normalizasyon durumları (küçük harf, U, CRLF): skor, kanonik (büyük harf, T) dizininkiyle birebir aynıysa
    'doğru işlendi' sayılır (bu bir dönüşümdür, sessiz yanlış değil).
  - Diğerleri (N, IUPAC, <200 nt, boş dizi, yinelenen ID, başlıksız dizi, ID çakışması): uyarı/açık hata
    (ValueError) beklenir. Hiç mesaj olmadan skor üretilmesi ya da kayıt kaybı = KALDI.
  - ValueError dışındaki istisnalar (KeyError, TypeError...) = anlaşılmaz çökme = KALDI.
Not: Bu test, topluluk modeli için ayrı bir skor arayüzü olmadığından çekirdek kütüphaneyi sınar
(score_fasta_kmer.py dahil tüm betikler bu fonksiyonları kullanır).
"""
import contextlib
import io
import os
import tempfile
import warnings

import _common as C
import numpy as np
import pandas as pd

R = C.R
cohort, _ = C.load_cohort()
F = R.features(cohort)
model = R.make_model("RF").fit(F["Dinük(16)"], cohort.label.values)

rng = np.random.default_rng(1)
base = "".join(rng.choice(list("ACGT"), 600))
other = "".join(rng.choice(list("ACGT"), 600))
withN = "".join("N" if rng.random() < 0.3 else c for c in base)
iupac = "".join(rng.choice(list("RY")) if rng.random() < 0.3 else c for c in base)

CASES = {
    "N içeren (%30 N)": (f">a\n{withN}\n", "uyarı"),
    "IUPAC (R/Y, %30)": (f">a\n{iupac}\n", "uyarı"),
    "<200 nt (150 nt)": (f">a\n{base[:150]}\n", "uyarı"),
    "boş dizi": (f">a\n>b\n{base}\n", "uyarı"),
    "yinelenen ID": (f">a\n{base}\n>a\n{other}\n", "uyarı"),
    "başlıksız dizi": (f"{base}\n>a\n{base}\n", "uyarı"),
    "pipe başlık ID çakışması": (f">x|1|2|ID1\n{base}\n>y|9|9|ID1\n{other}\n", "uyarı"),
    "küçük harf": (f">a\n{base.lower()}\n", "aynı"),
    "U içeren (RNA)": (f">a\n{base.replace('T', 'U')}\n", "aynı"),
    "CRLF satır sonu": (f">a\r\n{base[:300]}\r\n{base[300:]}\r\n", "aynı"),
}
N_EXPECTED = {"yinelenen ID": 2, "pipe başlık ID çakışması": 2, "boş dizi": 2, "başlıksız dizi": 2}

tmp = tempfile.mkdtemp(prefix="kt_a4_")


def run(text):
    p = os.path.join(tmp, "in.fa")
    open(p, "w", newline="").write(text)
    buf = io.StringIO()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            recs = R.read_fasta(p)
            df = pd.DataFrame({"id": list(recs), "seq": list(recs.values())})
            Fx = R.features(df)["Dinük(16)"]
            s = model.predict_proba(Fx)[:, 1]
    # ResourceWarning (kapatılmamış dosya vb.) kullanıcıya yönelik bir uyarı değildir; sayılmaz.
    msgs = [str(x.message) for x in w if not issubclass(x.category, ResourceWarning)] + ([buf.getvalue().strip()] if buf.getvalue().strip() else [])
    return recs, s, Fx, msgs


_, s_base, _, _ = run(f">a\n{base}\n")
rows, all_ok = [], True
for name, (text, expect) in CASES.items():
    try:
        recs, s, Fx, msgs = run(text)
    except ValueError as e:
        res, ok = f"AÇIK HATA: {e}", True
    except Exception as e:
        res, ok = f"ÇÖKME: {type(e).__name__}: {e}", False
    else:
        if expect == "aynı":
            d = abs(s[0] - s_base[0])
            ok = d == 0
            res = "doğru işlendi (skor birebir)" if ok else f"SESSİZ FARKLI SKOR (fark {d:.3g})"
        elif msgs:
            res, ok = f"UYARI: {msgs[0][:80]}", True
        elif name in N_EXPECTED and len(recs) < N_EXPECTED[name]:
            res, ok = f"SESSİZ KAYIP: {N_EXPECTED[name]} kayıt -> {len(recs)}", False
        else:
            extra = f", özellik toplamı {Fx[0].sum():.2f}" if "N" in name or "IUPAC" in name else ""
            res, ok = f"SESSİZ SKOR (p={s[0]:.3f}{extra})", False
    all_ok &= ok
    rows.append({"durum": name, "sonuç": res, "geçti": ok})
    print(f"{'OK  ' if ok else 'HATA'} {name:26s} {res}")

pd.DataFrame(rows).to_csv(os.path.join(C.RES, "a4_edge_inputs.csv"), index=False)
n_fail = sum(not r["geçti"] for r in rows)
C.record("A4 Uç girdiler", all_ok, f"{len(rows) - n_fail}/{len(rows)} durum doğru" +
         ("" if all_ok else f"; kalan: {', '.join(r['durum'] for r in rows if not r['geçti'])}"))
