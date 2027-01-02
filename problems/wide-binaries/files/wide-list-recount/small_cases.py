"""Independent finite controls for OpenSciLang wide-review-list (Python 3.10+).

Domain and test inputs from CalibratedGhosts, README.md and controls.py
(CC BY 4.0). Run with python -X utf8 -I small_cases.py. No files required.
"""
from collections import defaultdict
from fractions import Fraction


def bounds(n):
    """Bit i denotes row i. The first k rows are selected."""
    masks = range(1 << n)
    for k in range(n + 1):
        inside = (1 << k) - 1
        # Start with complete outcomes, then hide any subset of the rows.
        possible = defaultdict(list)
        for hits in range(1, 1 << n):
            missed = Fraction((hits & ~inside).bit_count(), hits.bit_count())
            for hidden in masks:
                seen = hits & ~hidden
                if seen:  # Both endpoints require at least one observed hit.
                    possible[seen, hidden].append(missed)

        for (seen, hidden), values in possible.items():
            total = seen.bit_count()
            lost = (seen & ~inside).bit_count()
            a = (hidden & inside).bit_count()
            b = hidden.bit_count() - a
            predicted = Fraction(lost, total + a), Fraction(lost + b, total + b)
            actual = min(values), max(values)
            if actual != predicted or len(values) != 1 << (a + b):
                raise AssertionError((n, k, seen, hidden, actual, predicted))
            yield k, seen, hidden, actual, len(values)


def velocities():
    """Compare two closed intervals in units of 10^-9 km/s.

    Each absolute input is in [1,10), so its tenth significant place is
    one unit. The threshold half4 + Dmax = 3 + 1 has two units of error.
    Touching intervals leave the sign unresolved.
    """
    unit = 10**9
    limit = 4 * unit
    for sign in (1, -1):
        for offset in (-unit, unit, 0, 1, -1, 3, -3, 4, -4):
            delta = sign * (limit + offset)
            lo, hi = abs(delta) - 1, abs(delta) + 1
            outcome = 1 if lo > limit + 2 else -1 if hi < limit - 2 else 0
            expected = {unit: 1, -unit: -1, 4: 1, -4: -1}.get(offset, 0)
            if outcome != expected:
                raise AssertionError((delta, outcome, expected))
            yield delta, offset, outcome


def main():
    lists = completions = 0
    for n in range(1, 6):
        cases = list(bounds(n))
        count = sum(case[-1] for case in cases)
        # Subtract lists without observed hits. A hidden row has two fillings.
        if len(cases) != (n + 1) * (3**n - 2**n) or count != (n + 1) * (4**n - 3**n):
            raise AssertionError((n, len(cases), count))
        print(f"n={n}  lists={len(cases)}  completions={count}")
        lists += len(cases)
        completions += count
    print(f"Checked {lists} endpoint pairs across {completions} completions.")
    for delta, offset, outcome in velocities():
        label = {-1: "below", 0: "unresolved", 1: "above"}[outcome]
        print(f"delta4={delta / 10**9:+.9f}  gap={offset / 10**9:+.9f} km/s  {label}")


if __name__ == "__main__":
    main()
