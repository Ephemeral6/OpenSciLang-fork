"""Exact angle and length accounting for the grouping lemma.
Angles are in units of pi. The test inputs use rational angles, not samples
of the random near-sphere construction. Python 3.9+ standard library.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from collections import Counter
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O")

R = F(1, 2)


def pack(belts, p):
    """Return (prisms, turns, H). Belts are pairs (length, exterior angles).
    A prism is (height, tuple of interior angles) and a turn is
    (assigned length, tuple of interior angles). Right-angle rims omitted.
    """
    assert belts and p >= 2
    delta = F(1, 2**p)
    d = 2 ** (p - 2)
    prisms, turns = [], []
    H = expected = F(0)
    for length, beta in belts:
        assert length > 0 and sum(beta) == 2
        assert all(0 < b < delta for b in beta)
        blocks = [beta[i : i + d] for i in range(0, len(beta), d)]
        expected += length * (len(blocks) + 2) / delta
        z = F(0)
        for block in blocks:
            B = sum(delta - b for b in block)
            z_next = (z - B) % delta
            t, u = R + z, R + B - z
            inner = tuple(1 - delta + b for b in block)
            prisms.append((length, inner + (R, R, t, u)))
            for b, c in zip(block, inner):
                turns.append((length, (1 - b, c, delta)))
            t_next = R + z_next
            m = (2 - u - t_next) / delta
            assert m.denominator == 1 and m >= 0
            turns.append((length, (u, t_next) + (delta,) * int(m)))
            H += length * (len(block) + m)
            z = z_next
        assert z == 0
    assert H == expected
    need = H
    while delta < F(1, 4):
        prisms.append((need, (delta, R - delta, R)))
        turns.append((need / 4, (R - delta, R - delta, 2 * delta) * 2))
        need /= 2
        delta *= 2
    prisms.append((need / 2, (delta, delta, R)))
    return prisms, turns, H


def audit(belts, prisms, turns):
    """Recount globally by actual angle values, including repeated ones."""
    left = Counter()
    for length, beta in belts:
        for b in beta:
            left[1 - b] += length
    for h, base in prisms:
        assert h > 0 and len(base) >= 3
        assert all(0 < a < 1 for a in base)
        assert sum(base) == len(base) - 2
        for a in base:
            left[a] += h
    for length, row in turns:
        assert length > 0 and sum(row) == 2
        for a in row:
            left[a] -= length
    assert left[R] >= 0
    # The remaining vertical right angles and all horizontal rims use 4R.
    assert all(n == 0 for a, n in left.items() if a != R)
    return len(left)


def test(p):
    k = 2**p
    # Deliberate repetitions and uneven final block sizes.
    n = k * k + 3
    flat = (F(2, n),) * n
    weights = [1 + i % 5 for i in range(n + 4)]
    varied = tuple(F(2 * w, sum(weights)) for w in weights)
    belts = [(F(3, 7), flat), (F(11, 5), varied)]
    prisms, turns, H = pack(belts, p)
    kinds = audit(belts, prisms, turns)
    print(
        "p, positions, prisms, turns, distinct angles, H:",
        p,
        sum(len(v) for _, v in belts),
        len(prisms),
        len(turns),
        kinds,
        H,
    )
    equal = [(F(5, 9), (F(1, 2 * k),) * (4 * k))]
    ps, ts, _ = pack(equal, p)
    assert all(
        row[0] == row[1] for _, row in ts if row[-1] == F(1, k) and len(row) == 3
    )
    assert ts[0][1][0] == ts[0][1][1]
    audit(equal, ps, ts)
    if p == 2:
        h, base = ps[-1]
        try:
            audit(equal, ps[:-1] + [(2 * h, base)], ts)
        except AssertionError:
            pass
        else:
            raise AssertionError("doubled last height not detected")
    try:
        audit(belts, prisms, turns[1:])
    except AssertionError:
        pass
    else:
        raise AssertionError("missing turn not detected")


if __name__ == "__main__":
    for level in (2, 3, 4, 5, 6):
        test(level)
    try:
        pack([(F(1), (F(1, 8),) * 16)], 3)
    except AssertionError:
        pass
    else:
        raise AssertionError("zero exterior angle accepted")
    print(
        "PASS: repeated angles, equal pair, uneven blocks, missing turn, doubled height, strict gap"
    )
