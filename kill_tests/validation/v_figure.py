"""
v_figure.py — Doğrulama şekli (sunum slaytı boyutunda, 13.33 x 7.5 in).
Girdi: results/validation/planted_raw.csv, real_audit.csv  ->  Çıktı: results/validation/validation_figure.png
Çalıştırma: python kill_tests/validation/v_figure.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
VAL = os.path.join(ROOT, "results", "validation")
FOCAL, GREY, DARK = "#0072B2", "#9A9A9A", "#555555"


def strip(ax, xs, vals, color, rng, size=40, alpha=0.6):
    for x, v in zip(xs, vals):
        ax.scatter(x + rng.uniform(-0.13, 0.13, len(v)), v, s=size, color=color, alpha=alpha,
                   edgecolor="none", zorder=2)
        ax.plot([x - 0.25, x + 0.25], [np.median(v)] * 2, color=color, lw=4, zorder=3,
                solid_capstyle="butt")


def make_fig(rcparams=True):
    if rcparams:
        plt.rcParams.update({"font.size": 24, "axes.labelsize": 24, "axes.titlesize": 24,
                             "xtick.labelsize": 18, "ytick.labelsize": 18, "legend.fontsize": 20,
                             "axes.spines.top": False, "axes.spines.right": False,
                             "axes.titlelocation": "left", "savefig.dpi": 200,
                             "savefig.bbox": "tight"})
    raw = pd.read_csv(os.path.join(VAL, "planted_raw.csv"))
    real = pd.read_csv(os.path.join(VAL, "real_audit.csv"))
    rng = np.random.default_rng(0)

    fig, (a, b) = plt.subplots(1, 2, figsize=(13.33, 7.5), gridspec_kw={"width_ratios": [1.35, 1]})

    # (a) sinyal gücü vs gerçek veri
    cats = ["S0 null", "S3 gerçek sinyal b=0.5", "S3 gerçek sinyal b=1.0", "S3 gerçek sinyal b=1.5"]
    labs = ["yok", "zayıf", "orta", "güçlü", "gerçek\nveri"]
    vals = [raw[raw.scenario == c].dinuc_auc.values for c in cats]
    strip(a, range(4), vals, GREY, rng)
    strip(a, [4], [real.dinuc_auc.values], FOCAL, rng, size=70, alpha=0.9)
    a.axhline(0.5, color=DARK, lw=1.5, ls="--", zorder=1)
    a.text(3.6, 0.505, "şans", color=DARK, fontsize=18, va="bottom")
    a.set_xticks(range(5), labs)
    a.set_xlabel("Bilerek eklenen sinyal")
    a.set_ylabel("Dinükleotid RF AUROC")
    a.set_title("Gerçek sonuç, sinyalsiz\nsimülasyonların hepsini geçiyor", pad=12)
    a.set_xlim(-0.6, 4.6)
    a.set_ylim(0.28, 0.92)

    # (b) eklenen kusurlar: naif değerlendirme vs Tool 1
    pairs = [("S1 kovaryat kısayolu", "naif negatif", "Tool 1 eşleştirme"),
             ("S2 izoform sızıntısı", "naif KFold", "Tool 1 grup CV")]
    for i, (sc, naive, tool) in enumerate(pairs):
        nv = raw[(raw.scenario == sc) & (raw.arm == naive)].dinuc_auc.values
        tv = raw[(raw.scenario == sc) & (raw.arm == tool)].dinuc_auc.values
        strip(b, [2 * i], [nv], GREY, rng)
        strip(b, [2 * i + 0.9], [tv], FOCAL, rng)
    b.axhline(0.5, color=DARK, lw=1.5, ls="--", zorder=1)
    b.set_xticks([0, 0.9, 2, 2.9], ["naif", "Tool 1", "naif", "Tool 1"])
    for x, t in ((0.45, "uzunluk/GC\nkısayolu"), (2.45, "izoform\nsızıntısı")):
        b.text(x, -0.2, t, transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=20)
    b.set_ylabel("AUROC (gerçek sinyal yok)")
    b.set_title("Kusurun yarattığı sahte\nbaşarıyı Tool 1 sıfırlıyor", pad=12)
    b.set_xlim(-0.5, 3.4)
    b.set_ylim(0.28, 0.92)
    fig.subplots_adjust(wspace=0.38, bottom=0.22)
    return fig


if __name__ == "__main__":
    f = make_fig()
    f.savefig(os.path.join(VAL, "validation_figure.png"))
    print("yazıldı:", os.path.join(VAL, "validation_figure.png"))
