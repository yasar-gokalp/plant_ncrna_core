"""
fm_common.py — FX-FM (docs/kill_test_protocol.md, "Fizibilite testi 2") için dondurulmuş RNA temel modeli gömmeleri.

Önceden sabit temsil: T -> U; pencere 1000 nt, adım 500 nt (son pencere sona hizalanır; kısa dizi tek pencere);
son katman, özel/pad tokenlar hariç token ortalaması; pencere vektörlerinin ortalaması = dizi gömmesi.
Birincil model: PlantRNA-FM (HF yangheng/PlantRNA-FM). İkincil (keşifsel): RNA-FM (rna-fm paketi, rna_fm_t12).
Gömmeler dizi içeriğinin sha1'iyle cache/fm_<model>.npz'ye yazılır (karıştırılmış/motifli diziler ayrı anahtar alır).
"""
import hashlib
import os
import sys

import _common as C
import numpy as np

WIN, STEP = 1000, 500
MODELS = {"plantrnafm": "PlantRNA-FM (birincil)", "rnafm": "RNA-FM (ikincil)"}
PRIMARY = "plantrnafm"


def _warn(msg):
    print(f"[UYARI] {msg}", file=sys.stderr, flush=True)


def to_rna(s):
    return s.upper().replace("T", "U")


def windows(s, W=WIN, S=STEP):
    L = len(s)
    if L <= W:
        return [s]
    starts = list(range(0, L - W + 1, S))
    if starts[-1] + W < L:
        starts.append(L - W)
    return [s[a:a + W] for a in starts]


def key(seq):
    return hashlib.sha1(seq.upper().encode()).hexdigest()


def _threads():
    """TORCH_NUM_THREADS / OMP_NUM_THREADS ayarlıysa ona uyar, yoksa tüm çekirdekler."""
    import torch
    n = os.environ.get("TORCH_NUM_THREADS") or os.environ.get("OMP_NUM_THREADS")
    torch.set_num_threads(max(1, int(n) if n else (os.cpu_count() or 1)))


# ---------------- modeller ----------------
class PlantRNAFM:
    name = "plantrnafm"
    hf = "yangheng/PlantRNA-FM"

    def __init__(self, trust_remote_code=False):
        from transformers import AutoModel, AutoTokenizer
        _threads()
        try:
            self.tok = AutoTokenizer.from_pretrained(self.hf, trust_remote_code=trust_remote_code)
            self.model = AutoModel.from_pretrained(self.hf, trust_remote_code=trust_remote_code).eval()
        except Exception as ex:
            import transformers
            hint = ("transformers 5.x, config'teki tamsayı dropout değerlerini reddediyor; çözüm: "
                    "pip install 'transformers>=4.38,<5' (Değişiklik 9)") if "Strict" in type(ex).__name__ else \
                   "uzak kod gerekiyorsa --trust-remote-code ile tekrar dene (HF deposundaki kodu çalıştırır)"
            raise RuntimeError(f"PlantRNA-FM yüklenemedi (transformers {transformers.__version__}; "
                               f"{type(ex).__name__}: {ex}). {hint}") from ex
        cfg = self.model.config
        self.dim = cfg.hidden_size
        self.max_tokens = getattr(cfg, "max_position_embeddings", None)

    def check(self, seq):
        """(token sayısı, bilinmeyen token sayısı, özel token sayısı) — tek pencere için."""
        enc = self.tok(to_rna(seq), return_special_tokens_mask=True)
        ids = enc["input_ids"]
        unk = self.tok.unk_token_id
        return len(ids), sum(i == unk for i in ids) if unk is not None else 0, int(sum(enc["special_tokens_mask"]))

    def embed_windows(self, wins, batch=8):
        import torch
        out = []
        with torch.no_grad():
            for i in range(0, len(wins), batch):
                enc = self.tok([to_rna(w) for w in wins[i:i + batch]], return_tensors="pt", padding=True,
                               return_special_tokens_mask=True)
                h = self.model(input_ids=enc["input_ids"], attention_mask=enc["attention_mask"]).last_hidden_state
                m = (enc["attention_mask"] * (1 - enc["special_tokens_mask"])).unsqueeze(-1).to(h.dtype)
                out.append(((h * m).sum(1) / m.sum(1).clamp(min=1)).numpy())
        return np.concatenate(out).astype(np.float64)


class RNAFM:
    name = "rnafm"

    def __init__(self, trust_remote_code=False):
        import fm
        _threads()
        self.model, self.alphabet = fm.pretrained.rna_fm_t12()
        self.model.eval()
        self.bc = self.alphabet.get_batch_converter()
        self.dim = 640
        self.max_tokens = 1024
        a = self.alphabet
        self._skip = {a.padding_idx, a.cls_idx, a.eos_idx}

    def check(self, seq):
        _, _, toks = self.bc([("x", to_rna(seq))])
        t = toks[0].tolist()
        return len(t), sum(i == self.alphabet.unk_idx for i in t), sum(i in self._skip for i in t)

    def embed_windows(self, wins, batch=8):
        import torch
        out = []
        with torch.no_grad():
            for i in range(0, len(wins), batch):
                _, _, toks = self.bc([(str(j), to_rna(w)) for j, w in enumerate(wins[i:i + batch])])
                h = self.model(toks, repr_layers=[12])["representations"][12]
                m = torch.ones_like(toks, dtype=h.dtype)
                for s in self._skip:
                    m = m * (toks != s).to(h.dtype)
                m = m.unsqueeze(-1)
                out.append(((h * m).sum(1) / m.sum(1).clamp(min=1)).numpy())
        return np.concatenate(out).astype(np.float64)


def load_model(name, trust_remote_code=False):
    return {"plantrnafm": PlantRNAFM, "rnafm": RNAFM}[name](trust_remote_code=trust_remote_code)


def embed_sequences(model, seq_list, batch=8):
    """Dizi gömmeleri (n, dim): her dizinin pencere vektörlerinin ortalaması."""
    wins, owner = [], []
    for n, s in enumerate(seq_list):
        w = windows(s)
        wins += w
        owner += [n] * len(w)
    E = model.embed_windows(wins, batch=batch)
    owner = np.array(owner)
    return np.stack([E[owner == n].mean(0) for n in range(len(seq_list))])


# ---------------- gereken diziler ----------------
def needed_sequences():
    """FX-FM'in G1–G3 için ihtiyaç duyduğu tüm diziler: gerçek, karıştırılmış (tohum 7), motifli (f 0.2/0.4/0.6,
    tohum 11). Dönüş: (sha1 -> dizi, id -> dizi (gerçek), özet sözlüğü)."""
    import fx_common as FX
    pos, ens, conf, seqs = FX.load_items()
    need = {}
    for s in seqs.values():
        need[key(s)] = s
    n_real = len(need)
    for s in FX.shuffled_map(seqs, seed=7).values():
        need[key(s)] = s
    n_shuf = len(need) - n_real
    n_pl = 0
    for f in (0.2, 0.4, 0.6):
        pm, _, chosen = FX.planted_map(seqs, list(pos.id), f, seed=11)
        for t in chosen:
            if key(pm[t]) not in need:
                need[key(pm[t])] = pm[t]
                n_pl += 1
    info = {"id": len(seqs), "gerçek": n_real, "karıştırılmış": n_shuf, "motifli": n_pl, "toplam": len(need),
            "pencere": sum(len(windows(s)) for s in need.values()),
            "ACGT dışı dizi": sum(bool(set(s.upper()) - set("ACGT")) for s in seqs.values())}
    if info["gerçek"] < info["id"]:
        _warn(f"{info['id'] - info['gerçek']} id başka bir id ile birebir aynı diziye sahip (aynı gömmeyi paylaşırlar)")
    return need, seqs, info


# ---------------- önbellek ----------------
def cache_path(name):
    return os.path.join(C.CACHE, f"fm_{name}.npz")


def load_cache(name):
    f = cache_path(name)
    if not os.path.exists(f):
        return {}
    z = np.load(f, allow_pickle=False)
    return dict(zip(z["keys"].tolist(), z["emb"]))


def save_cache(name, d):
    ks = sorted(d)
    tmp = cache_path(name) + ".part.npz"
    np.savez(tmp, keys=np.array(ks), emb=np.stack([d[k] for k in ks]))
    os.replace(tmp, cache_path(name))
