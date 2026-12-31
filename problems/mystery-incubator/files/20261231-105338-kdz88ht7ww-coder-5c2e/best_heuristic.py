"""Low-rank weight-tied cross-word MGU with Factorized Mixture of Softmaxes (MoS-2) & SWA.

Architecture & MDL design for Voynich EVA cross-quire prediction:
1. Minimal Gated Unit (MGU) with diagonal-plus-low-rank recurrent gate (rank=4) and
   full-rank candidate transition (W_hc) balances compact parameterization against
   rich Voynich morphological state tracking.
2. Factorized Two-Component Mixture of Softmaxes (MoS-2) with weight-tied embeddings:
   - Component 0 uses W_proj0 (H x E); Component 1 applies a low-rank dialect shift
     W_proj1 = W_proj0 + U_d @ V_d (rank=4), saving 104 params over two full heads
     while regularizing cross-quire output shifts.
   - Gauge-free binary mixing gate pi = sigmoid(h_eff @ w_pi + b_pi) eliminates the
     redundant 2-class softmax DOF (saving 25 params with zero expressivity loss).
   - Component-specific output biases b_out[k] (2 x 27) let each mixture component
     capture distinct Currier A vs Currier B unigram priors directly in probability space.
3. Undecaying prev_word context highway (h_eff = h_t + g_ctx * h_sep) carries latent
   dialect and collocation cues from prev_word across all positions of the current word.
4. Quire-size tempering (alpha = -0.50), variational hidden dropout (0.06), AdamW
   weight decay (4e-3), and Stochastic Weight Averaging (SWA) over the final 30% of
   cosine-annealed epochs improve cross-quire generalization with zero extra parameters.
"""
import math
import numpy as np

ALPHABET = list("abcdefghijklmnopqrstuvwxyz") + ["<END>"]
CHAR2ID = {c: i for i, c in enumerate(ALPHABET)}
END_ID = CHAR2ID["<END>"]
SEP_ID = len(ALPHABET)        # 27: boundary between prev_word and current word
VOCAB_IN = len(ALPHABET) + 1  # 28
VOCAB_OUT = len(ALPHABET)     # 27


def _sigmoid(x):
    return np.float32(1.0) / (
        np.float32(1.0) + np.exp(-np.clip(x, np.float32(-20.0), np.float32(20.0)))
    )


class VoynichModel:
    def __init__(self, embed_dim=10, hidden_dim=24, gate_rank=4, delta_rank=4, seed=42):
        self.E = embed_dim
        self.H = hidden_dim
        self.R = gate_rank
        self.Rd = delta_rank
        self.seed = seed
        self.max_prev = 10
        self.max_cur = 18
        self.params = {}
        self._init_params()
        # Deterministic read-only inference caches (pure functions of parameters + inputs)
        self._eg = None
        self._ec = None
        self._w_hg = None
        self._w_out0 = None
        self._w_out1 = None
        self._last_prev = None
        self._last_prev_h = None
        self._last_full_key = None
        self._last_full_h = None

    def _init_params(self):
        rng = np.random.default_rng(self.seed)
        E, H, R, Rd = self.E, self.H, self.R, self.Rd
        s_in = 1.0 / math.sqrt(E + H)
        s_out = 1.0 / math.sqrt(H)
        s_r = 1.0 / math.sqrt(math.sqrt(H * R))
        s_d = 1.0 / math.sqrt(math.sqrt(H * Rd))
        self.params = {
            "Emb": rng.normal(0.0, 0.2, (VOCAB_IN, E)).astype(np.float32),
            "W_xg": rng.normal(0.0, s_in, (E, H)).astype(np.float32),
            "U_hg": rng.normal(0.0, s_r, (H, R)).astype(np.float32),
            "V_hg": rng.normal(0.0, s_r, (R, H)).astype(np.float32),
            "d_hg": np.zeros(H, dtype=np.float32),
            "b_g": np.full(H, -1.0, dtype=np.float32),
            "W_xc": rng.normal(0.0, s_in, (E, H)).astype(np.float32),
            "W_hc": rng.normal(0.0, s_in, (H, H)).astype(np.float32),
            "b_c": np.zeros(H, dtype=np.float32),
            "W_proj0": rng.normal(0.0, s_out, (H, E)).astype(np.float32),
            "U_d": rng.normal(0.0, s_d, (H, Rd)).astype(np.float32),
            "V_d": rng.normal(0.0, s_d, (Rd, E)).astype(np.float32),
            "w_pi": rng.normal(0.0, s_out, (H,)).astype(np.float32),
            "b_pi": np.zeros(1, dtype=np.float32),
            "g_ctx": np.zeros(H, dtype=np.float32),
            "b_out": np.zeros((2, VOCAB_OUT), dtype=np.float32),
        }

    def _refresh_inference_tables(self):
        p = self.params
        Emb = p["Emb"]
        self._eg = Emb @ p["W_xg"] + p["b_g"]
        self._ec = Emb @ p["W_xc"] + p["b_c"]
        w_hg = p["U_hg"] @ p["V_hg"]
        w_hg[np.arange(self.H), np.arange(self.H)] += p["d_hg"]
        self._w_hg = w_hg
        emb_out_T = Emb[:VOCAB_OUT].T
        w_proj0 = p["W_proj0"]
        w_proj1 = w_proj0 + p["U_d"] @ p["V_d"]
        self._w_out0 = w_proj0 @ emb_out_T
        self._w_out1 = w_proj1 @ emb_out_T
        self._last_prev = None
        self._last_prev_h = None
        self._last_full_key = None
        self._last_full_h = None

    def fit(self, train_quires):
        self._init_params()
        # Quire-size tempering (alpha = -0.50 -> total quire weight scales as sqrt(len_q))
        # prevents large Currier B quires (e.g. Quire T) from dominating smaller quires.
        lengths = [max(len(ws), 1) for ws in train_quires.values()]
        mean_len = float(np.mean(lengths)) if lengths else 1.0
        quire_alpha = -0.50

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
        sep_pos = []
        seq_lens = []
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
            sep_pos.append(len(pw_ids))
            seq_lens.append(len(inp))

        T_max = max(seq_lens)
        X = np.full((N, T_max), SEP_ID, dtype=np.int32)
        Y = np.zeros((N, T_max), dtype=np.int32)
        M = np.zeros((N, T_max), dtype=np.float32)
        SP = np.array(sep_pos, dtype=np.int32)
        SL = np.array(seq_lens, dtype=np.int32)
        for i in range(N):
            L = seq_lens[i]
            X[i, :L] = seqs_in[i]
            Y[i, :L] = seqs_tgt[i]
            M[i, :L] = np.array(seqs_msk[i], dtype=np.float32) * np.float32(weights[i])

        # AdamW with cosine LR schedule, variational dropout, and late-stage SWA
        p = self.params
        m_adam = {k: np.zeros_like(v) for k, v in p.items()}
        v_adam = {k: np.zeros_like(v) for k, v in p.items()}
        swa_p = {k: v.copy() for k, v in p.items()}
        swa_n = 0
        rng = np.random.default_rng(self.seed + 101)

        epochs = 54
        bs = 256
        lr = 0.02
        wd = 4e-3
        drop = 0.06
        H = self.H
        idx_H = np.arange(H)
        eye_V = np.eye(VOCAB_IN, dtype=np.float32)
        total_steps = epochs * ((N + bs - 1) // bs)
        step = 0
        swa_start = int(epochs * 0.70)

        for ep in range(epochs):
            # Semi-sorted length bucketing reduces padding waste while keeping stochastic batches
            noisy_len = SL + rng.normal(0.0, 2.5, size=N)
            order = np.argsort(noisy_len)
            batches = [order[s:s + bs] for s in range(0, N, bs)]
            rng.shuffle(batches)

            for idx in batches:
                B = len(idx)
                T = int(SL[idx].max())
                xb = X[idx, :T]
                yb = Y[idx, :T]
                mb = M[idx, :T]
                spb = SP[idx]
                m_sum = np.float32(mb.sum())
                if m_sum <= 0.0:
                    continue

                Emb = p["Emb"]
                W_xg, b_g = p["W_xg"], p["b_g"]
                U_hg, V_hg, d_hg = p["U_hg"], p["V_hg"], p["d_hg"]
                W_xc, W_hc, b_c = p["W_xc"], p["W_hc"], p["b_c"]
                W_proj0, U_d, V_d = p["W_proj0"], p["U_d"], p["V_d"]
                w_pi, b_pi = p["w_pi"], p["b_pi"]
                g_ctx, b_out = p["g_ctx"], p["b_out"]

                W_hg = U_hg @ V_hg
                W_hg[idx_H, idx_H] += d_hg

                E_g = Emb @ W_xg + b_g
                E_c = Emb @ W_xc + b_c
                xb_T = xb.T
                xg_all = E_g[xb_T]
                xc_all = E_c[xb_T]

                # Variational (locked) hidden dropout mask shared across timesteps per sequence
                dmask = (rng.random((B, H)) >= drop).astype(np.float32) / np.float32(1.0 - drop)

                hs = np.zeros((T + 1, B, H), dtype=np.float32)
                fs = np.empty((T, B, H), dtype=np.float32)
                cs = np.empty((T, B, H), dtype=np.float32)

                for t in range(T):
                    hp = hs[t]
                    hp_d = hp * dmask
                    ft = _sigmoid(xg_all[t] + hp_d @ W_hg)
                    ct = np.tanh(xc_all[t] + (ft * hp_d) @ W_hc)
                    hs[t + 1] = (np.float32(1.0) - ft) * hp + ft * ct
                    fs[t], cs[t] = ft, ct

                # Undecaying prev_word context highway from state immediately after <SEP>
                H_out = hs[1:] * dmask[None, :, :]
                batch_ar = np.arange(B)
                h_sep_d = hs[spb + 1, batch_ar, :] * dmask
                H_eff = H_out + g_ctx[None, None, :] * h_sep_d[None, :, :]

                # Factorized MoS-2 with gauge-free binary mixing gate & component biases
                N_tok = T * B
                ar_tok = np.arange(N_tok)
                H_flat = H_eff.reshape(N_tok, H)
                yb_flat = yb.T.ravel()
                mb_flat = mb.T.ravel()
                w_tok = mb_flat / m_sum

                p1 = _sigmoid(H_flat @ w_pi + b_pi[0])
                p0 = np.float32(1.0) - p1

                emb_out = Emb[:VOCAB_OUT]
                emb_out_T = emb_out.T
                W_proj1 = W_proj0 + U_d @ V_d
                W_out0 = W_proj0 @ emb_out_T
                W_out1 = W_proj1 @ emb_out_T

                l0 = H_flat @ W_out0 + b_out[0]
                l0 -= l0.max(axis=1, keepdims=True)
                e0 = np.exp(l0)
                pr0 = e0 / e0.sum(axis=1, keepdims=True)

                l1 = H_flat @ W_out1 + b_out[1]
                l1 -= l1.max(axis=1, keepdims=True)
                e1 = np.exp(l1)
                pr1 = e1 / e1.sum(axis=1, keepdims=True)

                py0 = pr0[ar_tok, yb_flat]
                py1 = pr1[ar_tok, yb_flat]
                p_mix_y = p0 * py0 + p1 * py1 + np.float32(1e-12)
                post0 = (p0 * py0) / p_mix_y
                post1 = (p1 * py1) / p_mix_y

                dz1 = (p1 - post1) * w_tok
                dw_pi = H_flat.T @ dz1
                db_pi = np.array([dz1.sum()], dtype=np.float32)
                dh_flat = dz1[:, None] * w_pi[None, :]

                dl0 = pr0
                dl0[ar_tok, yb_flat] -= np.float32(1.0)
                dl0 *= (w_tok * post0)[:, None]

                dl1 = pr1
                dl1[ar_tok, yb_flat] -= np.float32(1.0)
                dl1 *= (w_tok * post1)[:, None]

                db_out = np.stack([dl0.sum(axis=0), dl1.sum(axis=0)], axis=0)
                dW_out0 = H_flat.T @ dl0
                dW_out1 = H_flat.T @ dl1
                dW_p0 = dW_out0 @ emb_out
                dW_p1 = dW_out1 @ emb_out

                dW_proj0 = dW_p0 + dW_p1
                dU_d = dW_p1 @ V_d.T
                dV_d = U_d.T @ dW_p1

                dEmb = np.zeros_like(Emb)
                dEmb[:VOCAB_OUT] += dW_out0.T @ W_proj0 + dW_out1.T @ W_proj1
                dh_flat += dl0 @ W_out0.T + dl1 @ W_out1.T

                dh_eff = dh_flat.reshape(T, B, H)
                dh_out = dh_eff * dmask[None, :, :]
                dg_ctx = (dh_eff * h_sep_d[None, :, :]).sum(axis=(0, 1))
                dh_sep = (dh_eff.sum(axis=0) * g_ctx[None, :]) * dmask
                dh_out[spb, batch_ar, :] += dh_sep

                dg_all = np.empty((T, B, H), dtype=np.float32)
                dc_all = np.empty((T, B, H), dtype=np.float32)
                dh_next = np.zeros((B, H), dtype=np.float32)

                for t in range(T - 1, -1, -1):
                    dh = dh_out[t] + dh_next
                    hp = hs[t]
                    hp_d = hp * dmask
                    ft, ct = fs[t], cs[t]

                    dc = dh * ft * (np.float32(1.0) - ct * ct)
                    dfh = dc @ W_hc.T
                    df = (dh * (ct - hp) + dfh * hp_d) * ft * (np.float32(1.0) - ft)

                    dg_all[t] = df
                    dc_all[t] = dc
                    dh_d = (dfh * ft + df @ W_hg.T) * dmask
                    dh_next = dh * (np.float32(1.0) - ft) + dh_d

                H_prev = hs[:-1] * dmask[None, :, :]
                H_prev_flat = H_prev.reshape(N_tok, H)
                FH_flat = (fs * H_prev).reshape(N_tok, H)
                dg_flat = dg_all.reshape(N_tok, H)
                dc_flat = dc_all.reshape(N_tok, H)

                dW_hg = H_prev_flat.T @ dg_flat
                dU_hg = dW_hg @ V_hg.T
                dV_hg = U_hg.T @ dW_hg
                dd_hg = np.diag(dW_hg).copy()
                dW_hc = FH_flat.T @ dc_flat

                oh_flat = eye_V[xb_T.ravel()]
                dE_g = oh_flat.T @ dg_flat
                dE_c = oh_flat.T @ dc_flat

                dW_xg = Emb.T @ dE_g
                db_g = dE_g.sum(axis=0)
                dW_xc = Emb.T @ dE_c
                db_c = dE_c.sum(axis=0)
                dEmb += dE_g @ W_xg.T + dE_c @ W_xc.T

                grads = {
                    "Emb": dEmb,
                    "W_xg": dW_xg,
                    "U_hg": dU_hg,
                    "V_hg": dV_hg,
                    "d_hg": dd_hg,
                    "b_g": db_g,
                    "W_xc": dW_xc,
                    "W_hc": dW_hc,
                    "b_c": db_c,
                    "W_proj0": dW_proj0,
                    "U_d": dU_d,
                    "V_d": dV_d,
                    "w_pi": dw_pi,
                    "b_pi": db_pi,
                    "g_ctx": dg_ctx,
                    "b_out": db_out,
                }

                gnorm = math.sqrt(sum(float((g * g).sum()) for g in grads.values()))
                if gnorm > 5.0:
                    sc = np.float32(5.0 / gnorm)
                    for k in grads:
                        grads[k] *= sc

                step += 1
                lr_t = np.float32(lr * 0.5 * (1.0 + math.cos(math.pi * step / total_steps)))
                b1 = np.float32(0.9)
                b2 = np.float32(0.999)
                eps = np.float32(1e-8)
                bc1 = np.float32(1.0 - 0.9 ** step)
                bc2 = np.float32(1.0 - 0.999 ** step)
                for k in p:
                    g = grads[k]
                    m_adam[k] = b1 * m_adam[k] + (np.float32(1.0) - b1) * g
                    v_adam[k] = b2 * v_adam[k] + (np.float32(1.0) - b2) * (g * g)
                    upd = (m_adam[k] / bc1) / (np.sqrt(v_adam[k] / bc2) + eps)
                    if k[0] in ("W", "U", "V", "w") or k == "Emb":
                        p[k] -= lr_t * (upd + np.float32(wd) * p[k])
                    else:
                        p[k] -= lr_t * upd

            if ep >= swa_start:
                swa_n += 1
                inv_n = np.float32(1.0 / swa_n)
                for k in p:
                    swa_p[k] += (p[k] - swa_p[k]) * inv_n

        if swa_n > 0:
            self.params = swa_p
        self._refresh_inference_tables()

    def n_params(self):
        return int(sum(v.size for v in self.params.values()))

    def _step(self, h, tok_id):
        f = _sigmoid(self._eg[tok_id] + h @ self._w_hg)
        c = np.tanh(self._ec[tok_id] + (f * h) @ self.params["W_hc"])
        return (np.float32(1.0) - f) * h + f * c

    def next_char_probs(self, word_prefix, prev_word=""):
        if self._eg is None:
            self._refresh_inference_tables()

        pw = prev_word[-self.max_prev:] if prev_word else ""

        # Compute or reuse h_sep (state immediately after prev_word + <SEP>)
        if self._last_prev == pw and self._last_prev_h is not None:
            h_sep = self._last_prev_h
        else:
            h_sep = np.zeros(self.H, dtype=np.float32)
            for ch in pw:
                tok = CHAR2ID.get(ch)
                if tok is not None:
                    h_sep = self._step(h_sep, tok)
            h_sep = self._step(h_sep, SEP_ID)
            self._last_prev = pw
            self._last_prev_h = h_sep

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
            h = h_sep
            for ch in word_prefix:
                tok = CHAR2ID.get(ch)
                if tok is not None:
                    h = self._step(h, tok)

        self._last_full_key = (pw, word_prefix)
        self._last_full_h = h

        p = self.params
        h_eff = h + p["g_ctx"] * h_sep

        z1 = float(h_eff @ p["w_pi"] + p["b_pi"][0])
        p1 = 1.0 / (1.0 + math.exp(-max(-20.0, min(20.0, z1))))
        p0 = 1.0 - p1

        b_out = p["b_out"]
        l0 = (h_eff @ self._w_out0 + b_out[0]).astype(np.float64)
        l0 -= l0.max()
        e0 = np.exp(l0)
        pr0 = e0 / e0.sum()

        l1 = (h_eff @ self._w_out1 + b_out[1]).astype(np.float64)
        l1 -= l1.max()
        e1 = np.exp(l1)
        pr1 = e1 / e1.sum()

        probs = p0 * pr0 + p1 * pr1
        # Ensure strictly positive probabilities and exact normalization
        probs = probs * (1.0 - 1e-9) + (1e-9 / VOCAB_OUT)
        probs /= probs.sum()
        return {ch: float(probs[i]) for i, ch in enumerate(ALPHABET)}
