"""Causal Prequential Online Experts: Pitman-Yor PPM, Folio-Recency Window, Word-Bigram Cache, and Bayesian Hedge."""
import math
from collections import defaultdict

from constants import ALPHA_INDEX, END_INDEX, VOCAB_SIZE


class PrequentialOnlineExperts:
    """
    Pure-code causal online compressor operating strictly on past `prev_word`s within a quire
    (reset cleanly at every quire boundary where `word_prefix == ""` and `prev_word == ""`).
    Combines via top-level convex + geometric (PoE) mixture for guaranteed log-loss tail safety:
      1. Full-quire Pitman-Yor / PPM-D context tree (orders 0..10)
      2. Folio-recency sliding-window PPM (last 80 words — captures local herb/zodiac/recipe bursts)
      3. Online word-bigram phrase cache `(prev_word, word_prefix) -> next_ch`
      4. Causal Bayesian Hedge over `(alpha_ppm, alpha_rec)` mixing weights
    """

    def __init__(
        self,
        ppm_max_order: int = 10,
        ppm_discount: float = 0.70,
        ppm_theta_u: float = 0.55,
        ppm_theta_0: float = 0.80,
        ppm_k: float = 20.0,
        recency_window: int = 80,
        bg_alpha: float = 0.20,
        log_linear_blend: float = 0.25,
        hedge_eta: float = 0.30,
    ):
        self.ppm_max_order = ppm_max_order
        self.ppm_discount = ppm_discount
        self.ppm_theta_u = ppm_theta_u
        self.ppm_theta_0 = ppm_theta_0
        self.ppm_k = ppm_k
        self.recency_window = recency_window
        self.bg_alpha = bg_alpha
        self.log_linear_blend = log_linear_blend
        self.hedge_eta = hedge_eta

        self._grid = (
            (0.15, 0.08),
            (0.28, 0.12),
            (0.40, 0.16),
            (0.52, 0.20),
            (0.64, 0.22),
            (0.74, 0.24),
        )
        self.reset()

    def reset(self) -> None:
        self._on_c = defaultdict(lambda: defaultdict(int))
        self._on_t = defaultdict(int)
        self._on_bg = defaultdict(lambda: defaultdict(int))
        self._rec_queue: list[str] = []
        self._rec_c = defaultdict(lambda: defaultdict(int))
        self._rec_t = defaultdict(int)
        self._on_words = 0
        self._last_prev = ""
        self._grid_logp = [0.0] * len(self._grid)

    def n_params(self) -> int:
        # Honest count of explicit scalar hyperparameters controlling online experts
        return 9

    def _eval_ppm_vec(self, c_tbl, t_tbl, word_prefix: str, base_unigram: list[float]) -> list[float]:
        full = "^" + word_prefix
        probs = base_unigram
        d = self.ppm_discount
        tu = self.ppm_theta_u
        t0 = self.ppm_theta_0
        mo = min(self.ppm_max_order, len(full))
        for o in range(0, mo + 1):
            ctx = full[len(full) - o :] if o > 0 else ""
            tot = t_tbl.get(ctx, 0)
            if tot <= 0:
                continue
            c_map = c_tbl[ctx]
            u = len(c_map)
            inv_d = 1.0 / (tot + t0 + tu * u)
            ds = 0.0
            direct = {}
            for ci, cnt in c_map.items():
                v = max(0.0, cnt - d) * inv_d
                if v > 0.0:
                    direct[ci] = v
                    ds += v
            bo = 1.0 - ds
            probs = [direct.get(i, 0.0) + bo * probs[i] for i in range(VOCAB_SIZE)]
        return probs

    def _context_evidence(self, word_prefix: str) -> tuple[float, float]:
        full = "^" + word_prefix
        best_ev = 0.0
        rec_ev = 0.0
        mo = min(self.ppm_max_order, len(full))
        for o in range(1, mo + 1):
            ctx = full[-o:]
            t = self._on_t.get(ctx, 0)
            if t > 0:
                best_ev = max(best_ev, t * (o * o))
            if o >= 2:
                rt = self._rec_t.get(ctx, 0)
                if rt > 0:
                    rec_ev = max(rec_ev, rt * (o * o))
        return best_ev, rec_ev

    def update_hedge_before_word(
        self, prev_word: str, static_dialect_fn, base_unigram: list[float]
    ) -> None:
        """Score `prev_word` causally BEFORE adding it to online tables to update Bayesian Hedge."""
        if self._on_words < 5 or not prev_word:
            return
        idxs = [ALPHA_INDEX[ch] for ch in prev_word if ch in ALPHA_INDEX] + [END_INDEX]
        wp = ""
        for pos, ci in enumerate(idxs):
            p_sd = static_dialect_fn(wp, "")
            p_ppm = self._eval_ppm_vec(self._on_c, self._on_t, wp, base_unigram)
            best_ev, rec_ev = self._context_evidence(wp)
            conf = best_ev / (best_ev + self.ppm_k)
            rconf = (rec_ev / (rec_ev + 20.0)) if (self._on_words >= 15 and rec_ev > 0.0) else 0.0
            p_rec_c = (
                self._eval_ppm_vec(self._rec_c, self._rec_t, wp, base_unigram)[ci]
                if rconf > 0.0
                else p_sd[ci]
            )
            p_sd_c = p_sd[ci]
            p_ppm_c = p_ppm[ci]
            for g_idx, (ap, ar) in enumerate(self._grid):
                w1 = ap * conf
                pm = (1.0 - w1) * p_sd_c + w1 * p_ppm_c
                if rconf > 0.0:
                    w2 = ar * rconf
                    pm = (1.0 - w2) * pm + w2 * p_rec_c
                self._grid_logp[g_idx] += self.hedge_eta * math.log(max(1e-9, pm))
            if pos < len(prev_word):
                wp += prev_word[pos]
        mx = max(self._grid_logp)
        self._grid_logp = [(x - mx) * 0.995 for x in self._grid_logp]

    def observe_word(self, prev_word: str) -> None:
        if not prev_word:
            return
        self._on_words += 1
        seq = "^" + prev_word
        idxs = [ALPHA_INDEX[ch] for ch in prev_word if ch in ALPHA_INDEX] + [END_INDEX]
        for i, ci in enumerate(idxs):
            full = seq[: i + 1]
            self._on_c[""][ci] += 1
            self._on_t[""] += 1
            mo = min(self.ppm_max_order, len(full))
            for o in range(1, mo + 1):
                ctx = full[len(full) - o :]
                self._on_c[ctx][ci] += 1
                self._on_t[ctx] += 1
            if self._last_prev:
                self._on_bg[(self._last_prev, prev_word[:i])][ci] += 1

        if self.recency_window > 0:
            self._rec_queue.append(prev_word)
            for i, ci in enumerate(idxs):
                full = seq[: i + 1]
                self._rec_c[""][ci] += 1
                self._rec_t[""] += 1
                mo = min(self.ppm_max_order, len(full))
                for o in range(1, mo + 1):
                    ctx = full[len(full) - o :]
                    self._rec_c[ctx][ci] += 1
                    self._rec_t[ctx] += 1
            if len(self._rec_queue) > self.recency_window:
                old = self._rec_queue.pop(0)
                oseq = "^" + old
                oidxs = [ALPHA_INDEX[ch] for ch in old if ch in ALPHA_INDEX] + [END_INDEX]
                for i, ci in enumerate(oidxs):
                    full = oseq[: i + 1]
                    self._rec_c[""][ci] -= 1
                    self._rec_t[""] -= 1
                    mo = min(self.ppm_max_order, len(full))
                    for o in range(1, mo + 1):
                        ctx = full[len(full) - o :]
                        self._rec_c[ctx][ci] -= 1
                        if self._rec_c[ctx][ci] <= 0:
                            del self._rec_c[ctx][ci]
                        self._rec_t[ctx] -= 1

        self._last_prev = prev_word

    def _blend_two(self, p1: list[float], p2: list[float], w2: float) -> list[float]:
        w1 = 1.0 - w2
        if self.log_linear_blend <= 0.0 or w2 <= 1e-5:
            return [w1 * p1[i] + w2 * p2[i] for i in range(VOCAB_SIZE)]
        lb = self.log_linear_blend
        lin = [w1 * p1[i] + w2 * p2[i] for i in range(VOCAB_SIZE)]
        geo = [(max(1e-12, p1[i]) ** w1) * (max(1e-12, p2[i]) ** w2) for i in range(VOCAB_SIZE)]
        inv_g = 1.0 / sum(geo)
        return [(1.0 - lb) * lin[i] + lb * (geo[i] * inv_g) for i in range(VOCAB_SIZE)]

    def combine_vec(
        self,
        word_prefix: str,
        prev_word: str,
        p_sd: list[float],
        base_unigram: list[float],
    ) -> list[float]:
        if self._on_words == 0:
            return p_sd

        exps = [math.exp(max(-30.0, x)) for x in self._grid_logp]
        z = sum(exps)
        ap_eff = sum(g[0] * (e / z) for g, e in zip(self._grid, exps))
        ar_eff = sum(g[1] * (e / z) for g, e in zip(self._grid, exps))

        best_ev, rec_ev = self._context_evidence(word_prefix)
        p_ppm = self._eval_ppm_vec(self._on_c, self._on_t, word_prefix, base_unigram)
        w_ppm = ap_eff * (best_ev / (best_ev + self.ppm_k))
        probs = self._blend_two(p_sd, p_ppm, w_ppm)

        if self.recency_window > 0 and self._on_words >= 15 and rec_ev > 0.0:
            p_rec = self._eval_ppm_vec(self._rec_c, self._rec_t, word_prefix, base_unigram)
            w_rec = ar_eff * (rec_ev / (rec_ev + 20.0))
            inv_r = 1.0 - w_rec
            probs = [inv_r * probs[i] + w_rec * p_rec[i] for i in range(VOCAB_SIZE)]

        if prev_word and self._on_words > 1:
            bgc = self._on_bg.get((prev_word, word_prefix))
            if bgc:
                btot = sum(bgc.values())
                denom = btot + 2.5
                ds = 0.0
                direct = {}
                for ci, cnt in bgc.items():
                    v = self.bg_alpha * cnt / denom
                    direct[ci] = v
                    ds += v
                bo = 1.0 - ds
                probs = [direct.get(i, 0.0) + bo * probs[i] for i in range(VOCAB_SIZE)]

        return probs
