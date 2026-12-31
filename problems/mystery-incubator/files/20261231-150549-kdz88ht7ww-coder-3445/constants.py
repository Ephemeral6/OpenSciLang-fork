"""Shared Voynich EVA alphabet constants and exact probability-vector helpers."""

ALPHABET = list("abcdefghijklmnopqrstuvwxyz") + ["<END>"]
ALPHA_INDEX = {ch: idx for idx, ch in enumerate(ALPHABET)}
VOCAB_SIZE = len(ALPHABET)
END_INDEX = VOCAB_SIZE - 1

# Voynich EVA gallows glyphs (Stolfi / Currier structural law: <=1 gallows in 98.4% of words)
GALLOWS_CHARS = frozenset("ktpf")
GALLOWS_INDICES = tuple(ALPHA_INDEX[ch] for ch in "ktpf")


def apply_odds_vec(mult_items: tuple[tuple[int, float], ...], base_vec: list[float]) -> list[float]:
    """Apply sparse multiplicative odds-ratio overrides and renormalize onto the simplex."""
    out = list(base_vec)
    for idx, mult in mult_items:
        out[idx] *= mult
    inv_sum = 1.0 / sum(out)
    return [x * inv_sum for x in out]
