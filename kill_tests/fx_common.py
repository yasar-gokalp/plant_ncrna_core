"""
fx_common.py — Fizibilite testi (FX, docs/kill_test_protocol.md "Fizibilite testi") için ortak çerçeve.

Her topluluk (v1, tohum 5000+) ve yayımlanan dış fold için:
  test   = test pozitifleri + 10 çekilişte bu pozitiflere eşlenmiş negatiflerin birleşimi (yayımlanan toplulukla aynı)
  eğitim = eğitim pozitifleri + 10 çekilişin eğitim negatiflerinin birleşimi (test id'leri hariç), sınıf ağırlıklı
Dizi skoru S çapraz fit edilir: dış eğitim setinde iç 5-kat OOF, test için tam dış eğitim seti.
Model A = RF(karıştırıcılar), Model B = RF(karıştırıcılar + S). ΔAUROC = B − A (eşleştirilmiş id bootstrap).
"""
import os
import random

import _common as C
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

assert C.DESIGN == "v1", "FX, v1 çekilişleriyle tanımlandı (KT_DESIGN=v1)"
R = C.R
N_BOOT = 2000
INNER = 5


# ---------------- veri ----------------
def load_items():
    """Pozitifler, 3 topluluğun çekilişleri, karıştırıcı matrisi (IV ile aynı), id -> dizi."""
    cohort, pos = C.load_cohort()
    pool = C.load_pool(cohort)
    ens = {e: C.ensemble_draws(pos, pool, e) for e in C.ENS_SEEDS}
    allneg = pd.concat([d for ds in ens.values() for d in ds]).drop_duplicates("id")
    items = pd.concat([pos, allneg], ignore_index=True).drop_duplicates("id").set_index("id")
    ann = C.load_annotation()
    ctx = C.genomic_context(items.index, ann).set_index("id")
    grp = ctx.bağlam.map({"intergenik": "intergenik", "antisense": "antisense", "örtüşen": "genik", "intronik": "genik"})
    conf = pd.DataFrame({
        "length": items.length, "gc": items.gc, "exon_count": items.exon_count, "isoform_count": items.isoform_count,
        "ctx_intergenik": (grp == "intergenik").astype(float), "ctx_antisense": (grp == "antisense").astype(float),
        "ctx_genik": (grp == "genik").astype(float), "bio_ncRNA": (ctx.biyotip == "ncRNA").astype(float),
        "log_dist": np.log10(ctx.uzaklık.fillna(1e7) + 1)}).astype(float)
    assert conf.notna().all().all(), "karıştırıcılarda eksik değer"
    seqs = items.seq.to_dict()
    return pos, ens, conf, seqs


def fold_sets(pos, draws, folds):
    """[(train_ids, train_y, test_ids, test_y)] — test seti yayımlanan toplulukla aynı."""
    out = []
    for tr_i, te_i in folds:
        te_neg = sorted({d.id.iloc[i] for d in draws for i in te_i})
        te_ids = list(pos.id.iloc[te_i]) + te_neg
        bad = set(te_ids)
        tr_neg = sorted({d.id.iloc[i] for d in draws for i in tr_i} - bad)
        tr_ids = list(pos.id.iloc[tr_i]) + tr_neg
        out.append((tr_ids, np.r_[np.ones(len(tr_i)), np.zeros(len(tr_neg))],
                    te_ids, np.r_[np.ones(len(te_i)), np.zeros(len(te_neg))]))
    return out


# ---------------- dizi temsilleri (skorlayıcılar) ----------------
def kmer_matrix(seq_list, k):
    import itertools
    km = ["".join(p) for p in itertools.product("ACGT", repeat=k)]
    return np.array([R.kfreq(s, km, k) for s in seq_list])


class KmerLR:
    """k-mer frekansları + L2 lojistik regresyon (sınıf ağırlıklı)."""
    def __init__(self, k):
        self.k = k

    def fit_predict(self, tr_seqs, ytr, te_seqs, seed=0):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000))
        m.fit(kmer_matrix(tr_seqs, self.k), ytr)
        return m.predict_proba(kmer_matrix(te_seqs, self.k))[:, 1]


class DinucRF:
    """Referans: yayımlanan dinükleotid RF (sınıf ağırlıklı)."""
    def fit_predict(self, tr_seqs, ytr, te_seqs, seed=0):
        F = lambda ss: R.features(pd.DataFrame({"seq": list(ss)}))["Dinük(16)"]  # noqa: E731
        m = RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42, class_weight="balanced")
        return m.fit(F(tr_seqs), ytr).predict_proba(F(te_seqs))[:, 1]


L_MAX = 3000
_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}


def onehot(seq_list, L=L_MAX):
    X = np.zeros((len(seq_list), 4, L), np.float32)
    M = np.zeros((len(seq_list), L), bool)
    for n, s in enumerate(seq_list):
        if len(s) > L:
            a = (len(s) - L) // 2
            s = s[a:a + L]
        for i, ch in enumerate(s):
            j = _IDX.get(ch)
            if j is not None:
                X[n, j, i] = 1.0
        M[n, :len(s)] = True
    return X, M


class CNN:
    """Küçük CNN: Conv1d(4→32, k=12) → ReLU → maskeli global max → dropout 0.3 → doğrusal.
    Ayarlar (Değişiklik 8) gerçek veri görülmeden sentetik pozitif kontrolle seçildi: 84 pozitif / 250 negatif rastgele
    dizi, pozitiflerin %60'ında 10-mer motif -> test AUROC 0.72–0.80 (tavan 0.80); %40 -> 0.54–0.63 (tavan 0.70).
    adv_lambda > 0 ise gradyan ters çevirme katmanıyla rakip başlık (adv_targets) eğitilir (F3)."""
    def __init__(self, n_filters=32, k=12, epochs=60, lr=1e-2, wd=1e-4, batch=32, seeds=(0, 1, 2),
                 adv_lambda=0.0):
        self.n_filters, self.k, self.epochs, self.lr, self.wd, self.batch = n_filters, k, epochs, lr, wd, batch
        self.seeds, self.adv_lambda = seeds, adv_lambda

    def _build(self, n_adv):
        import torch
        import torch.nn as nn

        class GRL(torch.autograd.Function):
            @staticmethod
            def forward(ctx, x, lam):
                ctx.lam = lam
                return x.view_as(x)

            @staticmethod
            def backward(ctx, g):
                return -ctx.lam * g, None

        nf, k = self.n_filters, self.k

        class Net(nn.Module):
            def __init__(self):
                super().__init__()
                self.conv = nn.Conv1d(4, nf, k)
                self.drop = nn.Dropout(0.3)
                self.head = nn.Linear(nf, 1)
                self.adv = nn.Sequential(nn.Linear(nf, 16), nn.ReLU(), nn.Linear(16, n_adv)) if n_adv else None

            def embed(self, x, m):
                h = torch.relu(self.conv(x))                      # (N, nf, L-k+1)
                mm = m[:, k - 1:].unsqueeze(1)                     # pencere sonu geçerli mi
                h = h.masked_fill(~mm, -1e4)
                return h.max(dim=2).values

            def forward(self, x, m, lam=0.0):
                z = self.embed(x, m)
                y = self.head(self.drop(z)).squeeze(1)
                a = self.adv(GRL.apply(z, lam)) if self.adv is not None else None
                return y, a, z
        return Net()

    def fit_predict(self, tr_seqs, ytr, te_seqs, seed=0, adv_tr=None, return_embed=False):
        import torch
        torch.set_num_threads(max(1, os.cpu_count() or 1))
        Xtr, Mtr = onehot(tr_seqs)
        Xte, Mte = onehot(te_seqs)
        Xtr, Mtr, Xte, Mte = map(torch.from_numpy, (Xtr, Mtr, Xte, Mte))
        y = torch.tensor(ytr, dtype=torch.float32)
        pw = torch.tensor((y == 0).sum().item() / max(1.0, (y == 1).sum().item()))
        n_adv = 0 if adv_tr is None else adv_tr.shape[1]
        A = None if adv_tr is None else torch.tensor(adv_tr, dtype=torch.float32)
        preds, embs_tr, embs_te = [], [], []
        for s in self.seeds:
            torch.manual_seed(1000 * seed + s)
            rng = np.random.default_rng(1000 * seed + s)
            net = self._build(n_adv)
            opt = torch.optim.Adam(net.parameters(), lr=self.lr, weight_decay=self.wd)
            bce = torch.nn.BCEWithLogitsLoss(pos_weight=pw)
            for _ in range(self.epochs):
                net.train()
                for b in np.array_split(rng.permutation(len(y)), max(1, len(y) // self.batch)):
                    b = torch.from_numpy(b)
                    out, adv, _ = net(Xtr[b], Mtr[b], self.adv_lambda)
                    loss = bce(out, y[b])
                    if adv is not None and self.adv_lambda > 0:
                        loss = loss + torch.nn.functional.mse_loss(adv, A[b])
                    opt.zero_grad()
                    loss.backward()
                    opt.step()
            net.eval()
            with torch.no_grad():
                preds.append(torch.sigmoid(net(Xte, Mte)[0]).numpy())
                if return_embed:
                    embs_tr.append(net.embed(Xtr, Mtr).numpy())
                    embs_te.append(net.embed(Xte, Mte).numpy())
        p = np.mean(preds, axis=0)
        if return_embed:
            return p, embs_tr, embs_te
        return p


# ---------------- çapraz fit + istifleme ----------------
def crossfit_scores(scorer, tr_seqs, ytr, te_seqs, seed):
    """Dış eğitim setinde iç 5-kat OOF skor + test skoru (tam dış eğitim setiyle)."""
    oof = np.zeros(len(ytr))
    skf = StratifiedKFold(INNER, shuffle=True, random_state=seed)
    for j, (a, b) in enumerate(skf.split(np.zeros(len(ytr)), ytr)):
        oof[b] = scorer.fit_predict([tr_seqs[i] for i in a], ytr[a], [tr_seqs[i] for i in b], seed=100 * seed + j)
    te = scorer.fit_predict(tr_seqs, ytr, te_seqs, seed=100 * seed + 99)
    return oof, te


def rf():
    return RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42, class_weight="balanced")


def run_stack(pos, draws, folds, conf, seqs, scorer, seed=0, seq_map=None):
    """Bir topluluk için havuzlanmış test tahminleri: A (karıştırıcılar) ve B (karıştırıcılar + S).
    seq_map: id -> dizi (karıştırma/motif yerleştirme için değiştirilmiş diziler)."""
    seqs = seq_map or seqs
    rows = []
    for k, (tr_ids, ytr, te_ids, yte) in enumerate(fold_sets(pos, draws, folds)):
        oof, te = crossfit_scores(scorer, [seqs[t] for t in tr_ids], ytr, [seqs[t] for t in te_ids], seed=seed + k)
        Ctr, Cte = conf.loc[tr_ids].values, conf.loc[te_ids].values
        pa = rf().fit(Ctr, ytr).predict_proba(Cte)[:, 1]
        pb = rf().fit(np.c_[Ctr, oof], ytr).predict_proba(np.c_[Cte, te])[:, 1]
        rows += [{"id": t, "y": int(y), "A": a, "B": b, "S": s, "fold": k}
                 for t, y, a, b, s in zip(te_ids, yte, pa, pb, te)]
    return pd.DataFrame(rows)


def paired_delta(df, col_b="B", col_a="A", seed=42):
    """ΔAUROC = AUROC(col_b) − AUROC(col_a), id bazlı eşleştirilmiş bootstrap %95 GA."""
    y, sa, sb, ids = df.y.values, df[col_a].values, df[col_b].values, df.id.values
    d0 = roc_auc_score(y, sb) - roc_auc_score(y, sa)
    rng = np.random.default_rng(seed)
    gs = np.unique(ids)
    mem = {g: np.where(ids == g)[0] for g in gs}
    vals = []
    for _ in range(N_BOOT):
        idx = np.concatenate([mem[g] for g in rng.choice(gs, len(gs))])
        if len(set(y[idx])) == 2:
            vals.append(roc_auc_score(y[idx], sb[idx]) - roc_auc_score(y[idx], sa[idx]))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return d0, lo, hi


def diff_of_deltas(df_real, df_shuf, seed=42):
    """[Δ(gerçek) − Δ(karıştırılmış)] için eşleştirilmiş bootstrap (aynı test satırları)."""
    m = df_real.merge(df_shuf[["id", "fold", "B"]].rename(columns={"B": "Bs"}), on=["id", "fold"])
    y, a, b, bs, ids = m.y.values, m.A.values, m.B.values, m.Bs.values, m.id.values

    def stat(ix):
        return (roc_auc_score(y[ix], b[ix]) - roc_auc_score(y[ix], a[ix])) - \
               (roc_auc_score(y[ix], bs[ix]) - roc_auc_score(y[ix], a[ix]))
    d0 = stat(np.arange(len(y)))
    rng = np.random.default_rng(seed)
    gs = np.unique(ids)
    mem = {g: np.where(ids == g)[0] for g in gs}
    vals = []
    for _ in range(N_BOOT):
        idx = np.concatenate([mem[g] for g in rng.choice(gs, len(gs))])
        if len(set(y[idx])) == 2:
            vals.append(stat(idx))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return d0, lo, hi


# ---------------- dinükleotid koruyan karıştırma (Altschul–Erickson) ----------------
def dinuc_shuffle(seq, rng):
    """Dinükleotid sayılarını ve ilk/son bazı birebir koruyan rastgele karıştırma (Euler yolu)."""
    if len(seq) < 3:
        return seq
    nodes = sorted(set(seq))
    edges = {c: [] for c in nodes}
    for a, b in zip(seq[:-1], seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    while True:
        lastedge = {c: rng.choice(edges[c]) for c in nodes if c != last and edges[c]}
        ok = True
        for c in lastedge:
            x, seen = c, set()
            while x != last:
                if x in seen or x not in lastedge:
                    ok = False
                    break
                seen.add(x)
                x = lastedge[x]
            if not ok:
                break
        if ok:
            break
    lists = {}
    for c in nodes:
        e = list(edges[c])
        if c in lastedge:
            e.remove(lastedge[c])
            rng.shuffle(e)
            e.append(lastedge[c])
        else:
            rng.shuffle(e)
        lists[c] = e
    out, pos_, x = [seq[0]], {c: 0 for c in nodes}, seq[0]
    for _ in range(len(seq) - 1):
        nxt = lists[x][pos_[x]]
        pos_[x] += 1
        out.append(nxt)
        x = nxt
    return "".join(out)


def shuffled_map(seqs, seed=7):
    rng = random.Random(seed)
    return {t: dinuc_shuffle(s, rng) for t, s in seqs.items()}


def planted_map(seqs, pos_ids, frac, motif_len=10, copies=2, seed=11):
    """Pozitiflerin `frac` oranına aynı rastgele motifi `copies` kez, yer değiştirmeyle (uzunluk korunur) yerleştirir."""
    rng = np.random.default_rng(seed)
    motif = "".join(rng.choice(list("ACGT"), motif_len))
    chosen = set(rng.choice(sorted(pos_ids), int(round(frac * len(pos_ids))), replace=False))
    out = dict(seqs)
    for t in sorted(chosen):                               # küme sırası hash'e bağlı (Değişiklik 10)
        s = list(out[t])
        L = len(s)
        a = (L - L_MAX) // 2 if L > L_MAX else 0          # CNN'in gördüğü merkez pencere
        b = a + min(L, L_MAX)
        starts = rng.choice(np.arange(a, max(a + 1, b - motif_len), motif_len * 2), copies, replace=False)
        for st in starts:
            s[st:st + motif_len] = motif
        out[t] = "".join(s)
    return out, motif, chosen
