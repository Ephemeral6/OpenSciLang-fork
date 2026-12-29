"""Independent verification script for pool/legacy-c4c0f9ed1532
(Rounding can decide a kepler_within_tolerance verdict).

Single-threaded, pure Python stdlib, zero bare asserts, no author code imported.
"""

from fractions import Fraction as F
from itertools import combinations

LOW, HIGH, HALF = F(199, 200), F(201, 200), F(1, 2)


def k_tol(t1, a1, t2, a2):
    """Exact rational equivalent of kernel/kepler/src/lib.rt:59-74."""
    if t1 == 0 or a1 == 0 or t2 == 0 or a2 == 0:
        return False
    lhs = (t1 * t1) * (a2 * a2 * a2)
    rhs = (t2 * t2) * (a1 * a1 * a1)
    return 199 * lhs <= 200 * rhs and 200 * rhs <= 201 * lhs


def k_range(t, a):
    return (t - HALF) ** 2 / (a + HALF) ** 3, (t + HALF) ** 2 / (a - HALF) ** 3


def first_rejection(T, A):
    """Exact half-integer transition scan for outer orbit (T, A)."""
    cuts = sorted(
        [A / (n + 0.5) for n in range(A)] + [(T / (n + 0.5)) ** (2.0 / 3.0) for n in range(T)]
    )
    for lo, hi in zip(cuts, cuts[1:]):
        if hi - lo < 1e-12:
            continue
        mid = 0.5 * (lo + hi)
        t, a = round(T / (mid ** 1.5)), round(A / mid)
        if not (k_tol(t, a, T, A) and k_tol(T, A, t, a)):
            shift = F(T * T * a * a * a, t * t * A * A * A) - 1
            return lo, hi, t, a, float(shift)
    return None


def main():
    print("=== 1. 18 passing benchmark pairs: interval stability under +-1/2 rounding ===")
    SYSTEMS = (
        dict(Mercury=(352, 387), Venus=(899, 723), EMB=(1461, 1000), Mars=(2748, 1524)),
        dict(Jupiter=(237, 260), Saturn=(589, 477), Uranus=(1680, 959), Neptune=(3296, 1503)),
        dict(Io=(177, 422), Europa=(355, 671), Ganymede=(715, 1070), Callisto=(1669, 1883)),
    )
    total = 0
    settled = []
    for orbs in SYSTEMS:
        for p, q in combinations(orbs, 2):
            total += 1
            if not k_tol(*orbs[p], *orbs[q]):
                raise SystemExit(f"Benchmark pair failed: {p}-{q}")
            (lo1, hi1), (lo2, hi2) = k_range(*orbs[p]), k_range(*orbs[q])
            if LOW <= lo2 / hi1 and hi2 / lo1 <= HIGH:
                settled.append(f"{p}-{q}")
    print(f"  All {total} pass; settled for every real orbit: {len(settled)} of {total}: {', '.join(settled)}")
    j_allow = 1.0 / 237.0 + 3.0 / 520.0
    print(f"  Jupiter (237, 260) first-order allowance 1/t + 3/(2a) = {j_allow:.6f} ({j_allow*100:.2f}%)")

    print("\n=== 2. JPL Table 1 (28 planet pairs) rounded into outer (3300, 1900) ===")
    JPL = dict(
        Mercury=("0.38709927", "149472.67411175"),
        Venus=("0.72333566", "58517.81538729"),
        EMB=("1.00000261", "35999.37244981"),
        Mars=("1.52371034", "19140.30268499"),
        Jupiter=("5.20288700", "3034.74612775"),
        Saturn=("9.53667594", "1222.49362201"),
        Uranus=("19.18916464", "428.48202785"),
        Neptune=("30.06992276", "218.45945325"),
    )
    orbit = {p: (F(36000) / F(rate), F(a)) for p, (a, rate) in JPL.items()}
    max_raw_dev = max(
        abs((orbit[q][0] ** 2 / orbit[q][1] ** 3) / (orbit[p][0] ** 2 / orbit[p][1] ** 3) - 1)
        for p, q in combinations(orbit, 2)
    )
    print(f"  Max unrounded K deviation across 28 pairs: {float(max_raw_dev):.6%}")
    rejected = []
    for p, q in combinations(orbit, 2):
        (t1, a1), (t2, a2) = orbit[p], orbit[q]
        t, a = round(3300 * t1 / t2), round(1900 * a1 / a2)
        if not k_tol(t, a, 3300, 1900):
            shift = float(F(3300 * 3300 * a * a * a, t * t * 1900 * 1900 * 1900) - 1)
            raw_shift = float((t2 ** 2 / a2 ** 3) / (t1 ** 2 / a1 ** 3) - 1)
            rejected.append((p, q, t, a, shift, raw_shift, float(a2 / a1)))
    print(f"  Rejected after rounding: {len(rejected)} of 28")
    for p, q, t, a, sh, rsh, ar in rejected:
        print(f"    {p}-{q}: ({t}, {a}, 3300, 1900) K_round={sh:+.2%} K_raw={rsh:+.2%} a_ratio={ar:.2f}")

    print("\n=== 3. First rejection ratio for exact Keplerian pairs ===")
    for outer in ((3300, 1900), (1650, 950)):
        lo, hi, t, a, sh = first_rejection(*outer)
        print(f"  outer={outer}: ratios {lo:.6f} to {hi:.6f}, inner=({t}, {a}), K_shift={sh:+.4%}")

    print("\n=== 4. Principia Phenomenon IV printed digits (no box rounding) ===")
    DAYS = dict(Mercury=879692, Venus=2246176, Earth=3652565, Mars=6869785, Jupiter=43325140, Saturn=107592750)
    KEPLER = dict(Mercury=38806, Venus=72400, Earth=100000, Mars=152350, Jupiter=519650, Saturn=951000)
    BULLIALDUS = dict(Mercury=38585, Venus=72398, Earth=100000, Mars=152350, Jupiter=522520, Saturn=954198)
    for name, dist in (("Kepler", KEPLER), ("Bullialdus", BULLIALDUS)):
        p1 = [f"{p}-{q}" for p, q in combinations(DAYS, 2) if k_tol(DAYS[p], dist[p], DAYS[q], dist[q])]
        p2 = [f"{p}-{q}" for p, q in combinations(DAYS, 2) if k_tol(DAYS[q], dist[q], DAYS[p], dist[p])]
        if p1 != p2:
            raise SystemExit(f"Order asymmetry for {name}")
        print(f"  {name}: {len(p1)} of 15 pass (symmetric): {', '.join(p1)}")
    ms_k = float(F(DAYS["Saturn"] ** 2 * KEPLER["Mercury"] ** 3, DAYS["Mercury"] ** 2 * KEPLER["Saturn"] ** 3) - 1)
    print(f"  Kepler Mercury-Saturn K diff: {ms_k:+.4%}")


if __name__ == "__main__":
    main()
