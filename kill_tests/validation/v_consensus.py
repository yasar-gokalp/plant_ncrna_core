"""
v_consensus.py — Tool 1 / EVlncRNA-net ile kodlama-potansiyeli araçlarının (CPC2, PlantLncBoost, opsiyonel Pfam)
aynı 84+84 eşleşmiş kohortta karşılaştırılması (Deniz Hoca'nın istediği tablo).

Soru: Kodlama-potansiyeli araçları (kodlar / kodlamaz) fonksiyonel EVLncRNAs pozitiflerini eşleşmiş Araport11
ncRNA kontrollerinden ayırıyor mu? Tool 1'in skoru bu araçların skorlarıyla ne kadar örtüşüyor?
Beklenti (önceden yazıldı): ikisi de lncRNA olduğu için kodlama araçları ~0.5 AUROC verir ve Tool 1 ile düşük
korelasyon gösterir; yüksek korelasyon Tool 1'in kodlama potansiyelini yeniden ölçtüğü anlamına gelirdi.

Girdi:
  data/raw/cohort_84_pairs.fa                              (168 dizi)
  results/audit/n1_evlncrnanet/n1_oof_evnet_dinucrf.csv    (Tool 1 Dinük RF ve EVlncRNA-net OOF skorları, gen grupları)
  Ortam değişkenleri: CPC2_HOME (CPC2_standalone v1.0.1, python3), PLANTLNCBOOST (PlantLncBoost reposu)
  Opsiyonel: PFAM_TBL — v_pfam.py çıktısı (results/validation/pfam_hits.tsv); varsa Pfam konsensüse eklenir.
Çalıştırma: CPC2_HOME=... PLANTLNCBOOST=... python kill_tests/validation/v_consensus.py
Çıktı: results/validation/consensus_scores.csv, consensus_table.md
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "results", "validation")
FA = os.path.join(ROOT, "data", "raw", "cohort_84_pairs.fa")
OOF = os.path.join(ROOT, "results", "audit", "n1_evlncrnanet", "n1_oof_evnet_dinucrf.csv")
os.makedirs(OUT, exist_ok=True)


def fast_auc(y, s):
    r = pd.Series(s).rank().values
    n1 = y.sum()
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y) - n1))


def group_ci(y, s, g, n=5000, seed=0):
    rng = np.random.default_rng(seed)
    ug = np.unique(g)
    mem = [np.where(g == k)[0] for k in ug]
    v = []
    for _ in range(n):
        ii = np.concatenate([mem[i] for i in rng.integers(0, len(ug), len(ug))])
        if 0 < y[ii].sum() < len(ii):
            v.append(fast_auc(y[ii], s[ii]))
    return np.percentile(v, [2.5, 97.5])


def read_fasta(p):
    seqs, name = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).upper().replace("U", "T") for k, v in seqs.items()}


def run_cpc2(fa, tmp):
    home = os.environ["CPC2_HOME"]
    out = os.path.join(tmp, "cpc2")
    subprocess.run([sys.executable, os.path.join(home, "bin", "CPC2.py"), "-i", fa, "-o", out],
                   check=True, cwd=home, env={**os.environ, "CPC_HOME": home}, capture_output=True)
    d = pd.read_csv(out + ".txt", sep="\t")
    d = d.rename(columns={"#ID": "id"})
    return d.set_index("id")[["coding_probability", "label"]].rename(
        columns={"coding_probability": "cpc2_coding_prob", "label": "cpc2_label"})


def run_plb(fa, tmp):
    from catboost import CatBoostClassifier
    home = os.environ["PLANTLNCBOOST"]
    feat = os.path.join(tmp, "plb_feat.csv")
    # PlantLncBoost ara dosyalarını çalışma klasörüne EKLEME kipinde yazar: her koşu temiz bir klasörde.
    # Alt betiklerini çıplak "python" ile çağırır: bu ortamın yorumlayıcısını "python" adıyla PATH'in başına koy.
    shim = os.path.join(tmp, "bin")
    os.makedirs(shim, exist_ok=True)
    # Sembolik bağlantı değil sarmalayıcı betik: venv yorumlayıcısı bağlantı üzerinden çağrılınca venv'i tanımaz.
    with open(os.path.join(shim, "python"), "w") as fh:
        fh.write(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n')
    os.chmod(os.path.join(shim, "python"), 0o755)
    env = {**os.environ, "PATH": shim + os.pathsep + os.environ.get("PATH", "")}
    r = subprocess.run([sys.executable, os.path.join(home, "Script", "Feature_extraction.py"), "-i", fa, "-o", feat],
                       capture_output=True, text=True, cwd=tmp, env=env)
    if r.returncode != 0 or not os.path.exists(feat):
        sys.exit("PlantLncBoost özellik çıkarımı başarısız:\n" + r.stderr[-2000:])
    d = pd.read_csv(feat)
    m = CatBoostClassifier()
    m.load_model(os.path.join(home, "Model", "PlantLncBoost_model.cb"))
    p = m.predict_proba(d.iloc[:, 1:])[:, 1]   # README: 1 = lncRNA
    r = pd.DataFrame({"plb_lnc_prob": p}, index=d.iloc[:, 0].astype(str).str.split().str[0])
    return r[~r.index.duplicated()]


def pfam_hits(tbl):
    """v_pfam.py çıktısı: Pfam 'gathering' eşiğini geçen alan bulunan dizi kimlikleri."""
    return set(pd.read_csv(tbl, sep="\t").id)


def main():
    seqs = read_fasta(FA)
    oof = pd.read_csv(OOF).set_index("id")
    with tempfile.TemporaryDirectory() as tmp:
        fa = os.path.join(tmp, "cohort.fa")
        with open(fa, "w") as fh:
            for k, s in seqs.items():
                fh.write(f">{k}\n{s}\n")
        cpc = run_cpc2(fa, tmp)
        plb = run_plb(fa, tmp)
    d = oof.join(cpc[~cpc.index.duplicated()]).join(plb)
    assert len(d) == len(oof) == 168, f"satır sayısı bozuldu: {len(d)}"
    missing = d[["cpc2_coding_prob", "plb_lnc_prob"]].isna().sum().to_dict()
    d["cpc2_noncoding_score"] = 1 - d.cpc2_coding_prob
    d["cpc2_noncoding"] = d.cpc2_label.eq("noncoding")
    d["plb_noncoding"] = d.plb_lnc_prob > 0.5
    have_pfam = bool(os.environ.get("PFAM_TBL"))
    if have_pfam:
        h = pfam_hits(os.environ["PFAM_TBL"])
        d["pfam_no_domain"] = ~d.index.isin(h)
    cons_cols = ["cpc2_noncoding", "plb_noncoding"] + (["pfam_no_domain"] if have_pfam else [])
    d["consensus_noncoding"] = d[cons_cols].astype(bool).all(axis=1)
    d["consensus_score"] = d[["cpc2_noncoding_score", "plb_lnc_prob"]].mean(axis=1)
    d.to_csv(os.path.join(OUT, "consensus_scores.csv"))

    y, g = d.label.values, d.group.values
    rows = []
    tools = [("Tool 1 (Dinük RF, OOF)", "dinuc_rf", "fonksiyonel vs eşleşmiş kontrol"),
             ("EVlncRNA-net (yeniden eğitildi, OOF)", "evnet", "fonksiyonel vs eşleşmiş kontrol"),
             ("CPC2 (1 − kodlama olasılığı)", "cpc2_noncoding_score", "kodlar / kodlamaz"),
             ("PlantLncBoost (lncRNA olasılığı)", "plb_lnc_prob", "kodlar / kodlamaz"),
             ("Konsensüs (CPC2+PLB ort.)", "consensus_score", "kodlar / kodlamaz")]
    for name, col, q in tools:
        s = d[col].values
        lo, hi = group_ci(y, s, g)
        rho = spearmanr(s, d.dinuc_rf).correlation if col != "dinuc_rf" else 1.0
        rows.append({"Araç": name, "Sorduğu soru": q, "AUROC": round(fast_auc(y, s), 3),
                     "%95 GA (gen grubu)": f"[{lo:.3f}, {hi:.3f}]", "Tool 1 ile Spearman ρ": round(rho, 2)})
    tab = pd.DataFrame(rows)
    calls = pd.DataFrame({
        "pozitif (n=84)": [d.loc[d.label == 1, c].mean() for c in cons_cols + ["consensus_noncoding"]],
        "kontrol (n=84)": [d.loc[d.label == 0, c].mean() for c in cons_cols + ["consensus_noncoding"]]},
        index=[{"cpc2_noncoding": "CPC2 'kodlamaz'", "plb_noncoding": "PlantLncBoost 'lncRNA'",
                "pfam_no_domain": "Pfam alanı yok", "consensus_noncoding": "Konsensüs 'kodlamaz'"}[c]
               for c in cons_cols + ["consensus_noncoding"]]).round(3)
    sub = d.consensus_noncoding.to_numpy(dtype=bool)
    sa = fast_auc(y[sub], d.dinuc_rf.values[sub])
    slo, shi = group_ci(y[sub], d.dinuc_rf.values[sub], g[sub])
    txt = ["# Tool 1 ve kodlama-potansiyeli araçları, aynı 84+84 eşleşmiş kohort", "",
           tab.to_markdown(index=False), "", "## Kodlamaz çağrı oranları", "", calls.to_markdown(), "",
           f"Konsensüs 'kodlamaz' alt kümesinde (poz {int(y[sub].sum())}, kontrol {int((1 - y[sub]).sum())}) "
           f"Tool 1 AUROC {sa:.3f} [{slo:.3f}, {shi:.3f}] (tüm kohortta {fast_auc(y, d.dinuc_rf.values):.3f}).",
           "", f"Eksik skor: {missing}. Pfam: {'dahil' if have_pfam else 'bu koşuda yok (PFAM_TBL verilmedi)'}."]
    open(os.path.join(OUT, "consensus_table.md"), "w").write("\n".join(txt) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
