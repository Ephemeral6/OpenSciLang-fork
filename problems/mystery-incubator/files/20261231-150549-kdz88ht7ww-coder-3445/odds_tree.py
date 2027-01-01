"""Quire-balanced (Kish N_eff) Sparse Odds-Ratio MDL Context Tree and Explicit Voynich Laws."""
import math
from collections import Counter, defaultdict

from constants import ALPHA_INDEX, END_INDEX, GALLOWS_CHARS, GALLOWS_INDICES, VOCAB_SIZE, apply_odds_vec


def collect_quire_balanced_counts(
    quire_dict: dict[str, list[str]],
    max_order: int,
    include_prev: bool = True,
    top_prev_words: set[str] | None = None,
):
    """
    Collect equal-quire-weighted counts plus Kish variance terms sum(w_q^2 * n_q)
    so large quires (e.g. Quire T at 49.4% of tokens) cannot drown smaller Currier A/Astro quires.
    """
    raw_c = defaultdict(lambda: defaultdict(float))
    raw_t = defaultdict(float)
    raw_t2 = defaultdict(float)
    cont_ctx = defaultdict(set)
    total_eff = 0.0

    n_q = max(1, len(quire_dict))
    avg_len = sum(len(ws) for ws in quire_dict.values()) / n_q

    for _, ws in quire_dict.items():
        if not ws:
            continue
        wt = avg_len / len(ws)
        wt2 = wt * wt
        prev = ""
        q_ctx_tot = defaultdict(int)
        for w in ws:
            seq = "^" + w
            idxs = [ALPHA_INDEX[ch] for ch in w] + [END_INDEX]
            for i, ci in enumerate(idxs):
                total_eff += wt
                full = seq[: i + 1]
                raw_c[""][ci] += wt
                raw_t[""] += wt
                q_ctx_tot[""] += 1
                cont_ctx[ci].add(full[-1])

                mo = min(max_order, len(full))
                for o in range(1, mo + 1):
                    ctx = full[len(full) - o :]
                    raw_c[ctx][ci] += wt
                    raw_t[ctx] += wt
                    q_ctx_tot[ctx] += 1

                if include_prev and i == 0 and prev:
                    p1 = f"P1:{prev[-1]}"
                    raw_c[p1][ci] += wt
                    raw_t[p1] += wt
                    q_ctx_tot[p1] += 1
                    if len(prev) >= 2:
                        p2 = f"P2:{prev[-2:]}"
                        raw_c[p2][ci] += wt
                        raw_t[p2] += wt
                        q_ctx_tot[p2] += 1
                    if top_prev_words and prev in top_prev_words:
                        pw = f"PW:{prev}"
                        raw_c[pw][ci] += wt
                        raw_t[pw] += wt
                        q_ctx_tot[pw] += 1
            prev = w
        for ctx, cnt in q_ctx_tot.items():
            raw_t2[ctx] += wt2 * cnt

    return raw_c, raw_t, raw_t2, cont_ctx, total_eff


def prune_sparse_odds_node(
    c_map: dict[int, float],
    tot: float,
    n_eff: float,
    p_vec: list[float],
    total_eff: float,
    thresh: float,
    beta: float = 1.3,
    gamma: float = 1.0,
) -> tuple[tuple[int, float], ...] | None:
    """
    Exact Closed-Form Sparse Odds-Ratio MDL Pruning.
    Evaluates every symbol (including zero-count phonotactic prohibitions!) and keeps only
    symbols whose binary KL gain exceeds `thresh`, then solves exact closed-form odds ratios:
        m_c = (q_c / p_c) * ((1 - P_S) / (1 - Q_S))
    so kept symbols match the smoothed target q_c exactly while unkept symbols preserve p_vec ratios.
    """
    if n_eff < 2.5 or tot <= 0.0:
        return None
    u = len(c_map)
    lam = n_eff / (n_eff + beta * u + gamma)
    bo = 1.0 - lam
    q = [lam * (c_map.get(i, 0.0) / tot) + bo * p_vec[i] for i in range(VOCAB_SIZE)]

    selected = []
    for i in range(VOCAB_SIZE):
        cnt = c_map.get(i, 0.0)
        p_par = max(1e-9, p_vec[i])
        p_ch = max(1e-9, min(1.0 - 1e-9, q[i]))
        gain = (
            cnt * math.log2(p_ch / p_par)
            + (tot - cnt) * math.log2(max(1e-9, 1.0 - p_ch) / max(1e-9, 1.0 - p_par))
        ) / total_eff
        if gain > thresh:
            selected.append((gain, i))

    if not selected:
        return None
    if len(selected) >= VOCAB_SIZE:
        selected.sort(reverse=True)
        selected = selected[: VOCAB_SIZE - 1]
    sel_set = {i for _, i in selected}

    q_s = sum(q[i] for i in sel_set)
    p_s = sum(p_vec[i] for i in sel_set)
    scale = max(1e-9, 1.0 - p_s) / max(1e-9, 1.0 - q_s)

    mult_items = []
    for i in sorted(sel_set):
        m = max(1e-4, min(1e4, (q[i] / max(1e-9, p_vec[i])) * scale))
        if abs(math.log(m)) > 0.05:
            mult_items.append((i, m))

    if not mult_items:
        return None

    applied = apply_odds_vec(tuple(mult_items), p_vec)
    node_gain = (
        sum(cnt * math.log2(max(1e-9, applied[i]) / max(1e-9, p_vec[i])) for i, cnt in c_map.items())
        / total_eff
    )
    if node_gain <= thresh * len(mult_items):
        return None
    return tuple(mult_items)


class KishOddsRatioTree:
    """
    Pure-code Voynich static structural model:
    - Order-0 Kneser-Ney continuation distribution
    - Variable-order (1..max_order) anchored sparse odds-ratio MDL context tree
    - Word-boundary (`prev_word` final char, 2-char suffix, top function words) residuals
    - Explicit Voynich structural laws (Gallows Exclusivity + Len-1 label <END> floor)
    """

    def __init__(
        self,
        max_order: int = 8,
        mdl_thresh: float = 1.0e-4,
        beta: float = 1.3,
        gamma: float = 1.0,
        top_prev_k: int = 40,
    ):
        self.max_order = max_order
        self.mdl_thresh = mdl_thresh
        self.beta = beta
        self.gamma = gamma
        self.top_prev_k = top_prev_k

        self.unigram: list[float] = [1.0 / VOCAB_SIZE] * VOCAB_SIZE
        self.nodes: dict[str, tuple[tuple[int, float], ...]] = {}
        self.prev_nodes: dict[str, tuple[tuple[int, float], ...]] = {}
        self.gallows_suppress: float = 1.0
        self.len1_end_floor: float = 0.0
        self.total_eff: float = 1.0
        self.node_dists: dict[str, list[float]] = {}

    def fit(self, train_quires: dict[str, list[str]]) -> None:
        wc = Counter(w for ws in train_quires.values() for w in ws)
        top_pw = {w for w, cnt in wc.most_common(self.top_prev_k) if cnt >= 40}

        raw_c, raw_t, raw_t2, cont_ctx, total_eff = collect_quire_balanced_counts(
            train_quires, self.max_order, include_prev=True, top_prev_words=top_pw
        )
        self.total_eff = max(1.0, total_eff)

        # Kneser-Ney continuation probability for order-0 backoff
        tot_cont = sum(len(s) for s in cont_ctx.values()) + 0.5 * VOCAB_SIZE
        self.unigram = [(len(cont_ctx.get(i, ())) + 0.5) / tot_cont for i in range(VOCAB_SIZE)]

        self.nodes = {}
        node_dists = {"": self.unigram}
        by_order = defaultdict(list)
        for ctx in raw_c:
            if ctx == "" or ctx.startswith(("P1:", "P2:", "PW:")):
                continue
            by_order[len(ctx)].append(ctx)

        for o in range(1, self.max_order + 1):
            for ctx in by_order[o]:
                p_vec = self.unigram
                anc = ctx[1:]
                while anc:
                    if anc in node_dists:
                        p_vec = node_dists[anc]
                        break
                    anc = anc[1:]
                tot = raw_t[ctx]
                n_eff = (tot * tot) / max(1e-9, raw_t2[ctx])
                kept = prune_sparse_odds_node(
                    raw_c[ctx], tot, n_eff, p_vec, self.total_eff, self.mdl_thresh, self.beta, self.gamma
                )
                if kept is not None:
                    self.nodes[ctx] = kept
                    node_dists[ctx] = apply_odds_vec(kept, p_vec)

        self.node_dists = node_dists

        # Word-boundary transitions (prev_word[-1], prev_word[-2:], top function words)
        self.prev_nodes = {}
        start_vec = node_dists.get("^", self.unigram)
        p1_dists = {}
        for ctx in [k for k in raw_c if k.startswith("P1:")]:
            tot = raw_t[ctx]
            n_eff = (tot * tot) / max(1e-9, raw_t2[ctx])
            kept = prune_sparse_odds_node(
                raw_c[ctx], tot, n_eff, start_vec, self.total_eff, self.mdl_thresh, self.beta, self.gamma
            )
            if kept is not None:
                self.prev_nodes[ctx] = kept
                p1_dists[ctx[3:]] = apply_odds_vec(kept, start_vec)

        p2_dists = {}
        for ctx in [k for k in raw_c if k.startswith("P2:")]:
            p_vec = p1_dists.get(ctx[-1], start_vec)
            tot = raw_t[ctx]
            n_eff = (tot * tot) / max(1e-9, raw_t2[ctx])
            kept = prune_sparse_odds_node(
                raw_c[ctx], tot, n_eff, p_vec, self.total_eff, self.mdl_thresh, self.beta, self.gamma
            )
            if kept is not None:
                self.prev_nodes[ctx] = kept
                p2_dists[ctx[3:]] = apply_odds_vec(kept, p_vec)

        for ctx in [k for k in raw_c if k.startswith("PW:")]:
            w = ctx[3:]
            p_vec = (
                p2_dists.get(w[-2:], p1_dists.get(w[-1], start_vec))
                if len(w) >= 2
                else p1_dists.get(w[-1], start_vec)
            )
            tot = raw_t[ctx]
            n_eff = (tot * tot) / max(1e-9, raw_t2[ctx])
            kept = prune_sparse_odds_node(
                raw_c[ctx], tot, n_eff, p_vec, self.total_eff, self.mdl_thresh, self.beta, self.gamma
            )
            if kept is not None:
                self.prev_nodes[ctx] = kept

        # Fit 2 explicit Voynich structural law parameters:
        # 1) Gallows exclusivity ratio; 2) Single-char label/word <END> floor
        g_after_g = t_after_g = g_no_g = t_no_g = len1_end = len1_tot = 0.0
        for ws in train_quires.values():
            for w in ws:
                len1_tot += 1.0
                if len(w) == 1:
                    len1_end += 1.0
                seen_g = False
                for i, ch in enumerate(w):
                    prev_c = w[i - 1] if i > 0 else "^"
                    if prev_c != "c" and i > 0:
                        if seen_g:
                            t_after_g += 1.0
                            if ch in GALLOWS_CHARS:
                                g_after_g += 1.0
                        else:
                            t_no_g += 1.0
                            if ch in GALLOWS_CHARS:
                                g_no_g += 1.0
                    if ch in GALLOWS_CHARS:
                        seen_g = True
        r1 = (g_after_g + 1.0) / (t_after_g + 20.0)
        r0 = (g_no_g + 1.0) / (t_no_g + 20.0)
        self.gallows_suppress = min(1.0, max(0.05, r1 / max(1e-6, r0)))
        self.len1_end_floor = min(0.15, (len1_end + 1.0) / (len1_tot + 20.0))

    def n_params(self) -> int:
        n = len(self.unigram)
        n += sum(len(v) for v in self.nodes.values())
        n += sum(len(v) for v in self.prev_nodes.values())
        n += 2  # gallows_suppress, len1_end_floor
        return n

    def predict_vec(self, word_prefix: str, prev_word: str = "") -> list[float]:
        full = "^" + word_prefix
        probs = self.unigram
        mo = min(self.max_order, len(full))
        for o in range(1, mo + 1):
            kd = self.nodes.get(full[len(full) - o :])
            if kd is not None:
                probs = apply_odds_vec(kd, probs)

        if not word_prefix and prev_word:
            pk1 = self.prev_nodes.get(f"P1:{prev_word[-1]}")
            if pk1 is not None:
                probs = apply_odds_vec(pk1, probs)
            if len(prev_word) >= 2:
                pk2 = self.prev_nodes.get(f"P2:{prev_word[-2:]}")
                if pk2 is not None:
                    probs = apply_odds_vec(pk2, probs)
            pkw = self.prev_nodes.get(f"PW:{prev_word}")
            if pkw is not None:
                probs = apply_odds_vec(pkw, probs)

        if word_prefix:
            changed = False
            if word_prefix[-1] != "c" and any(ch in GALLOWS_CHARS for ch in word_prefix):
                probs = list(probs)
                factor = 0.5 + 0.5 * self.gallows_suppress
                for gi in GALLOWS_INDICES:
                    probs[gi] *= factor
                changed = True
            if len(word_prefix) == 1 and probs[END_INDEX] < self.len1_end_floor * 0.5:
                if not changed:
                    probs = list(probs)
                probs[END_INDEX] = 0.5 * probs[END_INDEX] + 0.5 * (self.len1_end_floor * 0.5)
                changed = True
            if changed:
                inv = 1.0 / sum(probs)
                probs = [x * inv for x in probs]

        return probs
