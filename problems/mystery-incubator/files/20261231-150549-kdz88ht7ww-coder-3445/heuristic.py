"""
Pure-Code Voynich Cross-Quire MDL Predictive Model (NO neural nets, NO gradient descent).
Architecture:
  1. Kish-Balanced Sparse Odds-Ratio MDL Context Tree + Explicit Voynich Laws (`odds_tree.py`)
  2. Hierarchical Quire-Basis Bayesian Dialect Mixture (`dialect_mixture.py`)
  3. Causal Prequential Online Experts: Pitman-Yor PPM, Folio-Recency Window,
     Word-Bigram Phrase Cache, and Bayesian Hedge (`online_experts.py`)
"""
import sys
from pathlib import Path

_SYS_DIR = str(Path(__file__).resolve().parent)
if _SYS_DIR not in sys.path:
    sys.path.insert(0, _SYS_DIR)

from constants import ALPHABET, VOCAB_SIZE
from dialect_mixture import QuireDialectMixture
from odds_tree import KishOddsRatioTree
from online_experts import PrequentialOnlineExperts


class VoynichModel:
    """Explicit pure-code structural & prequential Voynich compressor."""

    def __init__(self):
        self.base_tree = KishOddsRatioTree(
            max_order=8,
            mdl_thresh=1.0e-4,
            beta=1.3,
            gamma=1.0,
            top_prev_k=40,
        )
        self.dialects = QuireDialectMixture(
            n_dialects=8,
            dialect_thresh=1.2e-4,
            dialect_max_order=3,
            dialect_eta=0.55,
            dialect_decay=0.995,
        )
        self.online = PrequentialOnlineExperts(
            ppm_max_order=10,
            ppm_discount=0.70,
            ppm_theta_u=0.55,
            ppm_theta_0=0.80,
            ppm_k=20.0,
            recency_window=80,
            bg_alpha=0.20,
            log_linear_blend=0.25,
            hedge_eta=0.30,
        )

    def fit(self, train_quires: dict[str, list[str]]) -> None:
        self.base_tree.fit(train_quires)
        self.dialects.fit(train_quires, self.base_tree)
        self.dialects.reset()
        self.online.reset()

    def n_params(self) -> int:
        return (
            self.base_tree.n_params()
            + self.dialects.n_params()
            + self.online.n_params()
        )

    def _static_dialect_vec(self, word_prefix: str, prev_word: str = "") -> list[float]:
        bp = self.base_tree.predict_vec(word_prefix, prev_word)
        return self.dialects.mix_vec(word_prefix, bp)

    def next_char_probs(self, word_prefix: str, prev_word: str = "") -> dict[str, float]:
        # Clean causal state management on word boundaries:
        # - Start of quire (word_prefix == "" and prev_word == ""): reset all online state
        # - Start of next word (word_prefix == "" and prev_word != ""): causally observe prev_word
        if not word_prefix:
            if not prev_word:
                self.dialects.reset()
                self.online.reset()
            else:
                self.online.update_hedge_before_word(
                    prev_word, self._static_dialect_vec, self.base_tree.unigram
                )
                self.dialects.update(prev_word, self.base_tree)
                self.online.observe_word(prev_word)

        p_sd = self._static_dialect_vec(word_prefix, prev_word)
        probs = self.online.combine_vec(word_prefix, prev_word, p_sd, self.base_tree.unigram)

        # Strict positive floor & normalization safety guard
        total = 0.0
        safe = [0.0] * VOCAB_SIZE
        for i in range(VOCAB_SIZE):
            v = probs[i] if probs[i] > 1e-12 else 1e-12
            safe[i] = v
            total += v
        inv = 1.0 / total
        return {ALPHABET[i]: safe[i] * inv for i in range(VOCAB_SIZE)}
