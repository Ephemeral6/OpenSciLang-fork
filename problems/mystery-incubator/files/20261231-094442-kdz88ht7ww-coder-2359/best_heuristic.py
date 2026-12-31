"""Compact cross-word character GRU language model for Voynich EVA text.

Processes `prev_word + <SEP> + word_prefix` through a single shared-parameter
GRU so the recurrent state jointly captures within-word Voynich morphology
(prefixes, gallows, cores, suffixes, length/position) and cross-word
dependencies / latent Currier A/B dialect context from `prev_word` with low
MDL parameter complexity.
"""
import math
import numpy as np

ALPHABET = list("abcdefghijklmnopqrstuvwxyz") + ["<END>"]
CHAR2ID = {c: i for i, c in enumerate(ALPHABET)}
END_ID = CHAR2ID["<END>"]
SEP_ID = len(ALPHABET)      # 27: boundary between prev_word and current word
VOCAB_IN = len(ALPHABET) + 1  # 28
VOCAB_OUT = len(ALPHABET)     # 27


def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -20.0, 20.0)))


class VoynichModel:
    def __init__(self, embed_dim=12, hidden_dim=28, seed=42):
        self.E = embed_dim
        self.H = hidden_dim
        self.seed = seed
        self.max_prev = 8
        self.max_cur = 16
        self.params = {}
        self._init_params()
        # Deterministic read-only inference caches (pure functions of parameters + inputs)
        self._eg = None
        self._ec = None
        self._last_prev = None
        self._last_prev_h = None
        self._last_full_key = None
        self._last_full_h = None

    def _init_params(self):
        rng = np.random.default_rng(self.seed)
        E, H = self.E, self.H
        s_in = 1.0 / math.sqrt(E + H)
        s_out = 1.0 / math.sqrt(H)
        self.params = {
            "Emb": rng.normal(0.0, 0.2, (VOCAB_IN, E)).astype(np.float32),
            "W_xg": rng.normal(0.0, s_in, (E, 2 * H)).astype(np.float32),
            "W_hg": rng.normal(0.0, s_in, (H, 2 * H)).astype(np.float32),
            "b_g": np.zeros(2 * H, dtype=np.float32),
            "W_xc": rng.normal(0.0, s_in, (E, H)).astype(np.float32),
            "W_hc": rng.normal(0.0, s_in, (H, H)).astype(np.float32),
            "b_c": np.zeros(H, dtype=np.float32),
            "W_out": rng.normal(0.0, s_out, (H, VOCAB_OUT)).astype(np.float32),
            "b_out": np.zeros(VOCAB_OUT, dtype=np.float32),
        }
        # Slight negative bias on update gate for stable initial memory retention
        self.params["b_g"][:H] = -1.0

    def _refresh_inference_tables(self):
        p = self.params
        self._eg = p["Emb"] @ p["W_xg"] + p["b_g"]
        self._ec = p["Emb"] @ p["W_xc"] + p["b_c"]
        self._last_prev = None
        self._last_prev_h = None
        self._last_full_key = None
        self._last_full_h = None

    def fit(self, train_quires):
        self._init_params()
        # Mild quire-size tempering so large quires (e.g., Currier B Quire T)
        # do not overwhelm smaller Currier A quires in cross-quire evaluation.
        lengths = [max(len(ws), 1) for ws in train_quires.values()]
        mean_len = float(np.mean(lengths)) if lengths else 1.0
        quire_alpha = -0.25

        pairs = []
        weights = []
        for q_id in sorted(train_quires.keys()):
            words = train_quires[q_id]
            wgt = (max(len(words), 1) / mean_len) ** quire_alpha
            prev = ""
            for w in words:
                pairs.append((prev, w))
                weights.append(wgt)
                prev = w

        N = len(pairs)
        if N == 0:
            self._refresh_inference_tables()
            return

        # Pre-encode sequences into padded matrices
        seqs_in = []
        seqs_tgt = []
        seqs_msk = []
        for prev, w in pairs:
            pw = prev[-self.max_prev:] if prev else ""
            cw = w[:self.max_cur]
            pw_ids = [CHAR2ID[c] for c in pw if c in CHAR2ID]
            cw_ids = [CHAR2ID[c] for c in cw if c in CHAR2ID]
            inp = pw_ids + [SEP_ID] + cw_ids
            tgt = [0] * len(pw_ids) + cw_ids + [END_ID]
            msk = [0.0] * len(pw_ids) + [1.0] * (len(cw_ids) + 1)
            seqs_in.append(inp)
            seqs_tgt.append(tgt)
            seqs_msk.append(msk)

        T_max = max(len(x) for x in seqs_in)
        X = np.full((N, T_max), SEP_ID, dtype=np.int32)
        Y = np.zeros((N, T_max), dtype=np.int32)
        M = np.zeros((N, T_max), dtype=np.float32)
        for i in range(N):
            L = len(seqs_in[i])
            X[i, :L] = seqs_in[i]
            Y[i, :L] = seqs_tgt[i]
            M[i, :L] = seqs_msk[i]
            M[i, :L] *= weights[i]

        # AdamW with cosine LR schedule
        p = self.params
        m_adam = {k: np.zeros_like(v) for k, v in p.items()}
        v_adam = {k: np.zeros_like(v) for k, v in p.items()}
        rng = np.random.default_rng(self.seed + 101)

        epochs = 32
        bs = 512
        lr = 0.02
        wd = 2e-4
        H = self.H
        total_steps = epochs * ((N + bs - 1) // bs)
        step = 0

        for _ in range(epochs):
            perm = rng.permutation(N)
            for s in range(0, N, bs):
                idx = perm[s:s + bs]
                B = len(idx)
                xb = X[idx]
                yb = Y[idx]
                mb = M[idx]
                active_cols = np.where(mb.sum(axis=0) > 0)[0]
                if len(active_cols) == 0:
                    continue
                T = int(active_cols[-1]) + 1
                xb = xb[:, :T]
                yb = yb[:, :T]
                mb = mb[:, :T]
                m_sum = float(mb.sum())

                Emb = p["Emb"]
                W_xg, W_hg, b_g = p["W_xg"], p["W_hg"], p["b_g"]
                W_xc, W_hc, b_c = p["W_xc"], p["W_hc"], p["b_c"]
                W_out, b_out = p["W_out"], p["b_out"]

                # Precompute input projections once per batch
                E_g = Emb @ W_xg + b_g  # (V_in, 2H)
                E_c = Emb @ W_xc + b_c  # (V_in, H)
                xb_T = xb.T  # (T, B)
                xg_all = E_g[xb_T]  # (T, B, 2H)
                xc_all = E_c[xb_T]  # (T, B, H)

                hs = np.zeros((T + 1, B, H), dtype=np.float32)
                zs = np.empty((T, B, H), dtype=np.float32)
                rs = np.empty((T, B, H), dtype=np.float32)
                cs = np.empty((T, B, H), dtype=np.float32)

                for t in range(T):
                    hp = hs[t]
                    gates = _sigmoid(xg_all[t] + hp @ W_hg)
                    zt = gates[:, :H]
                    rt = gates[:, H:]
                    ct = np.tanh(xc_all[t] + (rt * hp) @ W_hc)
                    hs[t + 1] = (1.0 - zt) * hp + zt * ct
                    zs[t], rs[t], cs[t] = zt, rt, ct

                # Vectorized output projection & softmax cross-entropy gradient
                H_flat = hs[1:].reshape(T * B, H)
                logits_flat = H_flat @ W_out + b_out
                logits_flat -= logits_flat.max(axis=1, keepdims=True)
                ex = np.exp(logits_flat)
                probs_flat = ex / ex.sum(axis=1, keepdims=True)

                yb_flat = yb.T.ravel()
                mb_flat = mb.T.ravel()
                dlogits_flat = probs_flat
                dlogits_flat[np.arange(T * B), yb_flat] -= 1.0
                dlogits_flat *= (mb_flat[:, None] / m_sum)

                dW_out = H_flat.T @ dlogits_flat
                db_out = dlogits_flat.sum(axis=0)
                dh_out = (dlogits_flat @ W_out.T).reshape(T, B, H)

                dg_all = np.empty((T, B, 2 * H), dtype=np.float32)
                dc_all = np.empty((T, B, H), dtype=np.float32)
                dh_next = np.zeros((B, H), dtype=np.float32)

                for t in range(T - 1, -1, -1):
                    dh = dh_out[t] + dh_next
                    hp = hs[t]
                    zt, rt, ct = zs[t], rs[t], cs[t]

                    dc = dh * zt * (1.0 - ct * ct)
                    dz = dh * (ct - hp) * zt * (1.0 - zt)
                    drh = dc @ W_hc.T
                    dr = drh * hp * rt * (1.0 - rt)

                    dg = np.concatenate((dz, dr), axis=1)
                    dg_all[t] = dg
                    dc_all[t] = dc
                    dh_next = dh * (1.0 - zt) + drh * rt + dg @ W_hg.T

                H_prev_flat = hs[:-1].reshape(T * B, H)
                RH_flat = (rs * hs[:-1]).reshape(T * B, H)
                dg_flat = dg_all.reshape(T * B, 2 * H)
                dc_flat = dc_all.reshape(T * B, H)

                dW_hg = H_prev_flat.T @ dg_flat
                dW_hc = RH_flat.T @ dc_flat

                xb_flat = xb_T.ravel()
                dE_g = np.zeros((VOCAB_IN, 2 * H), dtype=np.float32)
                np.add.at(dE_g, xb_flat, dg_flat)
                dE_c = np.zeros((VOCAB_IN, H), dtype=np.float32)
                np.add.at(dE_c, xb_flat, dc_flat)

                dW_xg = Emb.T @ dE_g
                db_g = dE_g.sum(axis=0)
                dW_xc = Emb.T @ dE_c
                db_c = dE_c.sum(axis=0)
                dEmb = dE_g @ W_xg.T + dE_c @ W_xc.T

                grads = {
                    "Emb": dEmb,
                    "W_xg": dW_xg,
                    "W_hg": dW_hg,
                    "b_g": db_g,
                    "W_xc": dW_xc,
                    "W_hc": dW_hc,
                    "b_c": db_c,
                    "W_out": dW_out,
                    "b_out": db_out,
                }

                gnorm = math.sqrt(sum(float((g * g).sum()) for g in grads.values()))
                if gnorm > 5.0:
                    sc = np.float32(5.0 / gnorm)
                    for k in grads:
                        grads[k] *= sc

                step += 1
                lr_t = lr * 0.5 * (1.0 + math.cos(math.pi * step / total_steps))
                b1, b2, eps = 0.9, 0.999, 1e-8
                bc1 = 1.0 - b1 ** step
                bc2 = 1.0 - b2 ** step
                for k in p:
                    g = grads[k]
                    m_adam[k] = b1 * m_adam[k] + (1.0 - b1) * g
                    v_adam[k] = b2 * v_adam[k] + (1.0 - b2) * (g * g)
                    upd = (m_adam[k] / bc1) / (np.sqrt(v_adam[k] / bc2) + eps)
                    if k.startswith("W") or k == "Emb":
                        p[k] -= lr_t * (upd + wd * p[k])
                    else:
                        p[k] -= lr_t * upd

        self._refresh_inference_tables()

    def n_params(self):
        return int(sum(v.size for v in self.params.values()))

    def _step(self, h, tok_id):
        H = self.H
        p = self.params
        gates = _sigmoid(self._eg[tok_id] + h @ p["W_hg"])
        z = gates[:H]
        r = gates[H:]
        c = np.tanh(self._ec[tok_id] + (r * h) @ p["W_hc"])
        return (1.0 - z) * h + z * c

    def next_char_probs(self, word_prefix, prev_word=""):
        if self._eg is None:
            self._refresh_inference_tables()

        pw = prev_word[-self.max_prev:] if prev_word else ""

        # Fast incremental prefix step when called sequentially on the same word
        if (
            self._last_full_key is not None
            and self._last_full_key[0] == pw
            and len(word_prefix) == len(self._last_full_key[1]) + 1
            and word_prefix[:-1] == self._last_full_key[1]
        ):
            ch = word_prefix[-1]
            tok = CHAR2ID.get(ch, SEP_ID)
            h = self._step(self._last_full_h, tok)
        else:
            if self._last_prev == pw and self._last_prev_h is not None:
                h = self._last_prev_h
            else:
                h = np.zeros(self.H, dtype=np.float32)
                for ch in pw:
                    tok = CHAR2ID.get(ch)
                    if tok is not None:
                        h = self._step(h, tok)
                h = self._step(h, SEP_ID)
                self._last_prev = pw
                self._last_prev_h = h
            for ch in word_prefix:
                tok = CHAR2ID.get(ch)
                if tok is not None:
                    h = self._step(h, tok)

        self._last_full_key = (pw, word_prefix)
        self._last_full_h = h

        p = self.params
        logits = (h @ p["W_out"] + p["b_out"]).astype(np.float64)
        logits -= logits.max()
        ex = np.exp(logits)
        probs = ex / ex.sum()
        # Ensure strictly positive probabilities and exact normalization
        probs = probs * (1.0 - 1e-9) + (1e-9 / VOCAB_OUT)
        probs /= probs.sum()
        return {ch: float(probs[i]) for i, ch in enumerate(ALPHABET)}
