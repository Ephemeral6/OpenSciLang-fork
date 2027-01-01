"""Zhu et al. (2009), Figs. 2 and 5. Run with Python 3, standard library.
https://doi.org/10.1186/1741-7007-7-14
https://pmc.ncbi.nlm.nih.gov/articles/PMC2681450/
"""
from cmath import phase, rect
from itertools import product
from math import asin, cos, degrees, radians

# Fig. 2 Results: n, bearing clockwise from north, r, half last places.
# Order throughout: normal vehicle, normal methoprene, delayed V, delayed M.
cells = [(12, 202.6, .714, .05, .0005), (10, 173, .713, .5, .0005),
         (11, 276.9, .58, .05, .005), (15, 291.6, .566, .05, .0005)]
merged = [(22, 189.2, .69, .05, .005), (26, 285.3, .567, .05, .0005)]

# Check that the printed cell centers used in witnesses round to both merges.
for i, (n, a, r, da, dr) in zip((0, 2), merged):
    pair = cells[i:i+2]
    z = sum(rect(m*s, radians(b)) for m, b, s, _, _ in pair) / n
    assert n == sum(row[0] for row in pair)
    assert abs(degrees(phase(z)) % 360 - a) < da and abs(abs(z) - r) < dr

# Fig. 5A supplies lower counts under normal lighting. Allow all remaining
# continuous flyers to fall in any cell, including the two normal cells.
fixed = (6, 2, 0, 0)
free = 62 - sum(row[0] for row in cells) - sum(fixed)
counts = [tuple(x+y for x, y in zip(fixed, split))
          for split in product(range(free+1), repeat=4) if sum(split) == free]
assert free == 6 and len(counts) == len(set(counts)) == 84


def means(axis, allocation, rounded=True):
    """Largest normal and smallest delayed M projections."""
    def mean(row, unknown, sign):
        n, a, r, da, dr = row
        # For these M cells and axes the cosine has no interior extremum.
        if not rounded:
            da = dr = 0
        assert all(abs(a-axis-180*k) > da for k in range(-2, 3))
        sums = (n*s*cos(radians(b-axis)) for s in (r-dr, r+dr)
                for b in (a-da, a+da))
        # Unknown headings oppose the axis in delayed M and align in normal M.
        return ((min if sign < 0 else max)(sums) + sign*unknown)/(n+unknown)

    _, normal, _, delayed = allocation
    return mean(cells[1], normal, 1), mean(cells[3], delayed, -1)


def contrast(axis, allocation, rounded=True):
    normal, delayed = means(axis, allocation, rounded)
    return delayed - normal


def witness(axis, allocation):
    # Hypothetical normal M along axis, delayed M opposite, at printed centers.
    print(f"M {axis} printed centers at {allocation}")
    for label, c in [("before", (0, 0, 0, 0)), ("after", allocation)]:
        n, d = means(axis, c, rounded=False)
        print(f"  {label}: normal {n:.10f}, delayed {d:.10f}, difference {d-n:.10f}")
        assert (d > n if label == "before" else d < n)


def turn(allocation):
    """Enclose the pooled clockwise turn using tangent angles to two disks."""
    width = 0
    for i, (n, _, r, da, dr) in zip((0, 2), merged):
        radius = sum(allocation[i:i+2])
        assert radius < n*(r-dr)  # neither disk reaches the origin
        width += da + degrees(asin(radius/(n*(r-dr))))
    center = merged[1][1] - merged[0][1]
    return center-width, center+width


if __name__ == "__main__":
    print(len(counts), "allocations; unknown counts (VN, MN, VD, MD)")
    for axis, threshold in [(315, .304), (0, .132)]:
        lower, c = min((contrast(axis, c), c) for c in counts)
        print(f"M {axis} lower {lower:.10f} at {c}")
        assert lower > threshold
    low, high = zip(*(turn(c) for c in counts))
    lo, hi = min(low), max(high)
    assert 27.72 < lo < hi < 164.48
    print(f"Pooled clockwise degrees [{lo:.10f}, {hi:.10f}]")
    west = (6, 2, 0, 6)
    assert west in counts
    witness(270, west)

    # Drop Fig. 5 entirely. Allocate the same 14 exclusions without minima.
    total = 62 - sum(row[0] for row in cells)
    unrestricted = [c for c in product(range(total+1), repeat=4) if sum(c) == total]
    assert total == 14 and len(unrestricted) == len(set(unrestricted)) == 680
    print("Without Fig. 5:", len(unrestricted), "allocations")
    bounds = [(contrast(315, c), c) for c in unrestricted]
    for k in range(total+1):
        lower, c = min((b, x) for b, x in bounds if x[0]+x[2] >= k)
        print(f"V >= {k}: M 315 lower {lower:.10f} at {c}")
        if lower > 0:
            break
    assert k == 1 and lower > .00109
    print("Minimum V count across either schedule:", k)
    value, c = min((contrast(315, x, rounded=False), x) for x in unrestricted
                   if x[0]+x[2] == 0)
    assert value < 0 and c == (0, 8, 0, 6)
    witness(315, c)
    low, high = zip(*(turn(c) for c in unrestricted))
    lo, hi = min(low), max(high)
    assert 24.10 < lo < hi < 168.10
    print(f"Pooled clockwise degrees [{lo:.10f}, {hi:.10f}]")
