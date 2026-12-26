"""Convex profiles for the two SB1 examples. Public outputs are aggregates only.

Re-use the stated radial-velocity model. Convert each floating-point input to
an exact rational before optimizing over all amplitude multipliers.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from fractions import Fraction as Q
from itertools import combinations

from data import SID, check, val, velocity, write
from motion import envelope, match, offset, outward, valid


def lines(obs):
    """Necessary and sufficient: k >= max(m * alpha + c) over these lines.

    A band stores (x, u, s, p), for an interval x + u*alpha +/- (s*k + p).
    There may be one fixed interval with s=0. Also impose k >= 0.
    """
    yield Q(0), Q(0)
    for (x, u, s, p), (y, v, t, q) in combinations(obs, 2):
        check(s + t > 0, "two fixed intervals")
        for sign in (-1, 1):
            yield sign * (u - v) / (s + t), (sign * (x - y) - p - q) / (s + t)


def envelope_lines(obs):
    """Upper hull, lowest slope first. Entries: left end, slope, intercept."""
    high = {}
    for m, c in lines(obs):
        high[m] = max(high.get(m, c), c)
    hull = []
    for m, c in sorted(high.items()):
        start = None
        while hull:
            x, n, d = hull[-1]
            z = (d - c) / (m - n)
            if x is None or x < z:
                start = z
                break
            hull.pop()
        hull.append((start, m, c))
    return hull


def optimum(obs):
    hull = envelope_lines(obs)
    # All the empirical minima are isolated, at a change from - to + slope.
    i = next(i for i, (_, m, _) in enumerate(hull) if m > 0)
    check(i > 0 and hull[i - 1][1] < 0, "expected an isolated minimum")
    alpha, m, c = hull[i]
    k = m * alpha + c
    check(all(p * alpha + q <= k for p, q in lines(obs)), "minimum below a line")
    check(band(obs, alpha, k)[0] == band(obs, alpha, k)[1], "tangency")
    return alpha, k, hull


def band(obs, alpha, k):
    lo = max(x + u * alpha - s * k - p for x, u, s, p in obs)
    hi = min(x + u * alpha + s * k + p for x, u, s, p in obs)
    return lo, hi


def interval(obs, k):
    lo = hi = None
    for m, c in lines(obs):
        if m == 0:
            if c > k:
                return None
        else:
            a = (k - c) / m
            if m > 0:
                hi = a if hi is None else min(hi, a)
            else:
                lo = a if lo is None else max(lo, a)
    check(lo is not None and hi is not None, "unbounded amplitude range")
    return None if hi < lo else (lo, hi)


def joint(x, y, differences, alpha, k):
    """Two common absolute velocities, plus the same common difference.

    This is a consistency test of interval constraints, not an orbit fit.
    """
    a, b = band(x, alpha, k)
    c, d = band(y, alpha, k)
    e, f = band(differences, alpha, k)
    return a <= b and c <= d and max(c - b, e) <= min(d - a, f)


def make_samples(sel, t, j):
    D, J, each = envelope(sel.stars[j])
    D, J = Q(outward(D)), Q(outward(J))
    p1, p2 = (Q(1, 2) + Q(outward(x)) for x in each)
    orb = t["orbit"][sel.keys[j, 1]]
    raw = [
        [r for r in t["epoch"].values() if int(r[SID]) == sel.keys[j, i] and valid(r)]
        for i in (1, 2)
    ]

    def one(r):
        x, s = map(Q, velocity(r))
        return x, -Q(offset(orb, val(r, "obs_time_rv"))), s, p1

    def two(r):
        x, s = map(Q, velocity(r))
        return x, Q(0), s, p2

    both = match(*raw)
    full = [one(r) for r in raw[0]]
    if not both:
        check(j == 1580247 and not raw[1] and len(full) == 17, "missing partner")
        return {"first": full}, []
    diff = [(Q(0), Q(0), Q(0), D)]
    for r, s in both:
        x, u, a, _ = one(r)
        y, _, b, _ = two(s)
        diff.append((y - x, -u, a + b, 1 + J))
    check((j, len(both), len(full), len(raw[1])) == (1641997, 32, 38, 35), "matched sample")
    return {"first": full, "matched_first": [one(r) for r, _ in both], "paired": diff}, [
        two(r) for r in raw[1]
    ]


def show(x):
    return f"{float(x):.8f}"


def run(sel, t, out):
    summary, segments = [], []
    for j in sorted(sel.flips):
        sets, second = make_samples(sel, t, j)
        if second:
            check(
                envelope_lines(sets["first"]) == envelope_lines(sets["matched_first"]),
                "extra six transits change the envelope",
            )
        for key, obs in sets.items():
            alpha, k, hull = optimum(obs)
            k1 = max(m + c for _, m, c in hull)
            row = dict(
                row1=j,
                test=key,
                n=len(obs) - (key == "paired"),
                alpha_min=show(alpha),
                k_min=show(k),
                k_one=show(k1),
            )
            for r in (3, 5):
                bounds = interval(obs, r)
                row[f"low{r}"], row[f"high{r}"] = map(show, bounds) if bounds else ("", "")
            if key == "first" and second:
                tests = [(alpha, k), (Q(1), k1)] + [(a, Q(5)) for a in interval(obs, 5)]
                check(
                    all(joint(obs, second, sets["paired"], a, b) for a, b in tests),
                    "coupled feasibility",
                )
            if key != "paired":
                # Minimum extra uniform allowance per datum at a fixed k.
                # Incorporate the baseline width into the intercept, optimize the remainder.
                for r in (3, 5):
                    shifted = [(x, u, Q(1), p + r * s) for x, u, s, p in obs]
                    extra = Q(0) if interval(obs, r) else optimum(shifted)[1]
                    row[f"extra{r}"] = show(extra)
            else:
                row["extra3"] = row["extra5"] = ""
            summary.append(row)
            if j == 1641997:
                # The plotted window only. No observation index or observation rows.
                left, right = Q(0), Q(2)
                nodes = [left] + [x for x, _, _ in hull[1:] if left < x < right] + [right]
                for x in nodes:
                    y = max(m * x + c for _, m, c in hull)
                    check(y == max(m * x + c for m, c in lines(obs)), "profile mismatch")
                    segments.append(dict(row1=j, test=key, alpha=show(x), k=show(y)))
        if second:
            rows = []
            for a, r in [
                ("1", "3"),
                ("1", "5"),
                ("1.2", "5"),
                ("1.02214", "4.7952"),
                ("1.02214", "4.7953"),
            ]:
                buckets = (sets["first"], second, sets["paired"])
                ends = [v for group in buckets for v in band(group, Q(a), Q(r))]
                expected = joint(*buckets, Q(a), Q(r))
                # Given A,B,C, the feasible first velocities form A ∩ (B-C).
                # Check independently that the printed endpoints preserve feasibility.
                al, ah, bl, bh, cl, ch = map(Q, map(show, ends))
                check(
                    expected == (bl <= bh and cl <= ch and max(al, bl - ch) <= min(ah, bh - cl)),
                    "printed joint endpoints",
                )
                row = dict(row1=j, alpha=a, k=r)
                row.update(zip(("al", "ah", "bl", "bh", "cl", "ch"), map(show, ends)))
                row["joint"] = int(expected)
                rows.append(row)
            write(out / "joint.csv", rows)
    write(out / "amplitudes.csv", summary)
    write(out / "profiles.csv", segments)
