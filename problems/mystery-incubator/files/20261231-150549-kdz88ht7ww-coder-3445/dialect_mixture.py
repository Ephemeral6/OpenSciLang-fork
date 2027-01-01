"""Hierarchical Quire-Basis Bayesian Dialect Mixture (Currier A/B & Scribal Hand Switching)."""
import math
from collections import Counter

from constants import ALPHA_INDEX, END_INDEX, VOCAB_SIZE, apply_odds_vec
from odds_tree import KishOddsRatioTree, collect_quire_balanced_counts, prune_sparse_odds_node


class QuireDialectMixture:
    """
    Clusters training quires deterministically via Jensen-Shannon divergence over bigram profiles
    (capturing Currier A, Currier B, Astronomical/Zodiac, and Davis's scribal hand variations),
    fits non-double-counted hierarchical sparse odds-ratio residuals per profile, and infers
    a causal Bayesian posterior over profiles from `prev_word` within each held-out quire.
    """

    def __init__(
        self,
        n_dialects: int = 8,
        dialect_thresh: float = 1.2e-4,
        dialect_max_order: int = 3,
        dialect_eta: float = 0.55,
        dialect_decay: float = 0.995,
    ):
        self.n_dialects = n_dialects
        self.dialect_thresh = dialect_thresh
        self.dialect_max_order = dialect_max_order
        self.dialect_eta = dialect_eta
        self.dialect_decay = dialect_decay
        self.dialect_nodes: list[dict[str, tuple[tuple[int, float], ...]]] = []
        self._logp: list[float] = [0.0]

    @staticmethod
    def _cluster_quires(train_quires: dict[str, list[str]], k: int) -> list[list[str]]:
        qids = sorted(q for q, ws in train_quires.items() if ws)
        if len(qids) <= k:
            return [[q] for q in qids]

        bg_dists = {}
        for q in qids:
            c = Counter()
            tot = 0
            for w in train_quires[q]:
                s = "^" + w + "$"
                for i in range(len(s) - 1):
                    c[s[i : i + 2]] += 1
                    tot += 1
            bg_dists[q] = {bg: cnt / max(1, tot) for bg, cnt in c.items()}

        def jsd(d1: dict[str, float], d2: dict[str, float]) -> float:
            div = 0.0
            for key in set(d1) | set(d2):
                p = d1.get(key, 0.0)
                qv = d2.get(key, 0.0)
                m = 0.5 * (p + qv)
                if p > 0.0:
                    div += 0.5 * p * math.log2(p / m)
                if qv > 0.0:
                    div += 0.5 * qv * math.log2(qv / m)
            return div

        medoids = [max(qids, key=lambda q: sum(jsd(bg_dists[q], bg_dists[o]) for o in qids))]
        while len(medoids) < k:
            nxt = max(
                [q for q in qids if q not in medoids],
                key=lambda q: min(jsd(bg_dists[q], bg_dists[m]) for m in medoids),
            )
            medoids.append(nxt)

        for _ in range(10):
            clusters = {m: [] for m in medoids}
            for q in qids:
                best_m = min(medoids, key=lambda m: jsd(bg_dists[q], bg_dists[m]))
                clusters[best_m].append(q)
            new_m = [
                min(ms, key=lambda x: sum(jsd(bg_dists[x], bg_dists[y]) for y in ms))
                for ms in clusters.values()
                if ms
            ]
            if set(new_m) == set(medoids):
                break
            medoids = new_m

        return [clusters[m] for m in medoids if clusters.get(m)]

    def fit(self, train_quires: dict[str, list[str]], base_tree: KishOddsRatioTree) -> None:
        self.dialect_nodes = []
        if self.n_dialects < 2 or len(train_quires) < 2:
            self.reset()
            return

        clusters = self._cluster_quires(train_quires, self.n_dialects)
        for members in clusters:
            sub_tr = {q: train_quires[q] for q in members}
            sc, st, st2, _, _ = collect_quire_balanced_counts(
                sub_tr, self.dialect_max_order, include_prev=False
            )
            d_nodes: dict[str, tuple[tuple[int, float], ...]] = {}
            for o in range(1, self.dialect_max_order + 1):
                for ctx in [k for k in sc if len(k) == o]:
                    base_p = base_tree.node_dists.get(ctx)
                    if base_p is None:
                        base_p = base_tree.unigram
                        anc = ctx[1:]
                        while anc:
                            if anc in base_tree.node_dists:
                                base_p = base_tree.node_dists[anc]
                                break
                            anc = anc[1:]
                    # Apply already-kept lower-order dialect shifts to prevent double-counting
                    eff_p = base_p
                    for lo in range(1, o):
                        dk = d_nodes.get(ctx[-lo:])
                        if dk is not None:
                            eff_p = apply_odds_vec(dk, eff_p)
                    tot = st[ctx]
                    n_eff = (tot * tot) / max(1e-9, st2[ctx])
                    kept = prune_sparse_odds_node(
                        sc[ctx],
                        tot,
                        n_eff,
                        eff_p,
                        base_tree.total_eff,
                        self.dialect_thresh,
                        base_tree.beta,
                        base_tree.gamma,
                    )
                    if kept is not None:
                        d_nodes[ctx] = kept
            self.dialect_nodes.append(d_nodes)
        self.reset()

    def reset(self) -> None:
        self._logp = [0.0] * max(1, len(self.dialect_nodes))

    def n_params(self) -> int:
        n = sum(len(v) for dn in self.dialect_nodes for v in dn.values())
        if self.dialect_nodes:
            n += 2  # dialect_eta, dialect_decay
        return n

    def _dialect_vec(self, d_idx: int, word_prefix: str, base_vec: list[float]) -> list[float]:
        full = "^" + word_prefix
        dn = self.dialect_nodes[d_idx]
        probs = base_vec
        mo = min(self.dialect_max_order, len(full))
        for o in range(1, mo + 1):
            kd = dn.get(full[len(full) - o :])
            if kd is not None:
                probs = apply_odds_vec(kd, probs)
        return probs

    def update(self, prev_word: str, base_tree: KishOddsRatioTree) -> None:
        if not self.dialect_nodes or not prev_word:
            return
        idxs = [ALPHA_INDEX[ch] for ch in prev_word if ch in ALPHA_INDEX] + [END_INDEX]
        wp = ""
        for pos, ci in enumerate(idxs):
            bp = base_tree.predict_vec(wp, "")
            for d_idx in range(len(self.dialect_nodes)):
                dp = self._dialect_vec(d_idx, wp, bp)
                self._logp[d_idx] += self.dialect_eta * math.log(max(1e-9, dp[ci]))
            if pos < len(prev_word):
                wp += prev_word[pos]
        mx = max(self._logp)
        self._logp = [(lp - mx) * self.dialect_decay for lp in self._logp]

    def mix_vec(self, word_prefix: str, base_vec: list[float]) -> list[float]:
        if not self.dialect_nodes:
            return base_vec
        exps = [math.exp(max(-30.0, lp)) for lp in self._logp]
        z = sum(exps)
        ws = [e / z for e in exps]
        mixed = [0.0] * VOCAB_SIZE
        for d_idx, wd in enumerate(ws):
            if wd < 1e-4:
                continue
            dp = self._dialect_vec(d_idx, word_prefix, base_vec)
            for i in range(VOCAB_SIZE):
                mixed[i] += wd * dp[i]
        return mixed
