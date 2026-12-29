"""Integer grid + one-clamp certificate for a local LJ packing. Run with assertions enabled."""
from fractions import Fraction as Q
from math import ceil, isqrt
from itertools import product
from pathlib import Path
from hashlib import sha256
import argparse
import json
import zipfile

import numpy as np


C0, C1 = Q("0.999956829463"), Q("0.999956829464")
A, B, W, R0 = Q(".784"), Q(".884"), Q(10), Q("36.1")
TICK = 2 * 10**15
S = 2**24
DIG = 10**15


def inputs(root):
    d = root / "problems/crystals/files"
    j = d / "20261227-031208-gavinnull-13c8/cert-R36.json"
    p = d / "20261229-084732-gavinnull-fae4/pts-a0784.npz"
    for f, h in [(j, "2601a52bde32ddd938658b87d876efef6bd7eb57312ea5e13ab1a0dc8370a89c"),
                 (p, "59f6ae38cdfd6d7a033d8f903a4684cedf38429859874e2d8a4efbe7d08f8cbc")]:
        # Treat a CRLF checkout of the JSON like LF.
        raw = f.read_bytes()
        if f == j:
            raw = raw.replace(b"\r\n", b"\n")
        print(f.name, sha256(raw).hexdigest())
        assert sha256(raw).hexdigest() == h
    with zipfile.ZipFile(p) as z:
        assert sum(x.file_size for x in z.infolist()) < 12_000_000
        assert sorted(x.filename for x in z.infolist()) == ["X.npy", "Y.npy", "count.npy", "pole.npy"]
    with np.load(p, allow_pickle=False) as z:
        x, y, p, n = (z[k] for k in ("X", "Y", "pole", "count"))
    assert all(v.ndim == 1 and v.dtype.kind == "i" for v in (x, y, p, n))
    assert len(x) == len(y) == len(p) == sum(map(int, n)) and n.min() > 0
    return json.loads(j.read_text(encoding="utf-8")), x, y, p, list(map(int, n))


def units(x):
    y = x * TICK
    assert y.denominator == 1
    return int(y)


def slots(data, n):
    r, h = Q(data["R"]), Q(data["h"])
    ends = list(map(Q, data["ramp_ends"]))
    assert r == 36 and h == Q(1, 50) and len(ends) == len(data["ramp_coef"])
    assert ends == sorted(set(ends)) and min(ends) > 1 + h and max(ends) <= r
    radii = list(map(Q, data["radii"]))
    weights = list(map(Q, data["weights"]))
    assert len(radii) == len(weights) == 2 and 0 < radii[0] < radii[1] < 1
    assert min(weights) > 0
    lam, d = Q(data["lam"]), Q(data["D"])
    z = lam / (1 - Q(29999, 10**12))
    assert 0 < lam < z and d > 0
    a = list(map(Q, data["ramp_coef"]))
    assert min(a) > 0
    out = [(C0 * radii[0], C1 * radii[1])]
    masses = [z * sum(weights)]
    for b, u in zip(ends, a):
        out.append(((b - h) * C0, b * C1))
        masses.append(z * u * (2*b - h))
    assert all(ceil(m) == k for m, k in zip(masses, n))
    print("shell mass", float(masses[0]), "first atom mass", float(z * weights[0]))
    print("ramp slots, points", len(a), sum(n[1:len(out)]))
    # Volumes use 4*pi, tail density uses 1/(4*pi), so cancel pi first.
    first = len(out)
    t = Q("35.99")
    assert t <= C0*r and C1*r < R0
    caps = []
    for i in range(first, len(n)):
        hi = t + h
        mass = z * d * (hi**3 - t**3) / (3*C0**3)
        need = mass if hi <= R0 else W * mass/(W - A)
        assert ceil(need) == n[i], (i, need, n[i])
        if hi > R0:
            caps.append((W * (1 - mass/n[i]), i))
        out.append((t, hi))
        masses.append(need)
        t = hi
    assert t - h < R0 + W <= t
    print("tail slots, points, stop", len(n) - first, sum(n[first:]), t)
    limit, slot = min(caps)
    print("first slot cap", slot, float(limit), limit, out[slot], n[slot])
    print("slot count deficits at .785", sum(cap < Q(".785") for cap, _ in caps))
    assert len(out) == len(n) and all(m <= k for m, k in zip(masses, n))
    assert min(lo for lo, hi in out) > Q(".974")
    width = max(hi - lo for lo, hi in out)
    print("max slot width", width, "min origin distance bound", min(e[0] for e in out))
    assert width < Q(".0202")
    # Suffices for every a <= .785: use pi > 3 and square the positive quantities.
    aa = Q(".785")
    assert 2*(12*C0**3*(W-aa))**2 > (W*z*d*aa**3)**2
    print("exterior splice feasible through", aa)
    def moment(k):
        shells = sum(v / q**k for v, q in zip(weights, radii))
        # Work on the scale of the energy. Integrate against d(r^2).
        ramps = sum(c * ((b-h)**(2-k) - b**(2-k))
                    for c, b in zip(a, ends)) / (h * (k//2 - 1))
        return (shells + ramps + d*r**(3-k)/(k-3)) / C0**k

    v = moment(12) / 2 - moment(6)
    for factor in (lam, z):
        print("ceil(energy * 1e15)", ceil(factor * v * DIG))
    comparisons(n, first, z, d, h, ends, masses, caps)
    return [(units(lo), units(hi)) for lo, hi in out], limit


def comparisons(n, first, z, d, h, ends, masses, caps):
    # For comparison only.  Audit the conservative product pi_hi/pi_lo separately.
    pi_low, pi_high = Q("3.14159265"), Q(355, 113)
    def atan(x, k):
        return sum((-1)**i*Q(1, (2*i+1)*x**(2*i+1)) for i in range(k))
    lower = 16*atan(5, 10)-4*atan(239, 11)
    upper = 16*atan(5, 11)-4*atan(239, 10)
    assert 3 < pi_low < lower < upper < pi_high
    print("two upper estimates of tail density (approx)", float(z*d/(4*C0**3*pi_low)),
          float(z*d/(4*C0**3*lower)))
    def table(hc, span):
        counts = [ceil(t) for t in masses[:first]]
        t = Q("35.99")
        while t < R0 + span:
            mass = (t**2 + t*h + h*h/3) * h * z*d/C0**3 * pi_high/pi_low
            if t + h > R0:
                mass *= span/(span-hc)
            counts.append(ceil(mass))
            t += h
        return counts
    for aa, width in [(A, W), (Q(".738863"), W), (Q(".785"), W),
                      (A, Q(5)), (Q(".738863"), Q(4)), (Q(".7389"), Q(4)),
                      (Q(".738863"), Q(3)), (Q(".785"), Q("10.01"))]:
        req = table(aa, width)
        avail = n if width >= 5 else table(Q(".738863"), Q(4))
        bad = [i for i, (u, v) in enumerate(zip(req, avail)) if u > v]
        print("W, a, slots, demand, deficits on common slots, first ten",
              float(width), float(aa), len(req), sum(req), len(bad), bad[:10])
        if aa <= A and width == W:
            assert len(req) == len(n) and not bad
            fcc = Q("1.4142135")/aa**3
            goal = W/(W-aa)*z*d/(4*C0**3*pi_low)
            assert Q("1.4142135")**2 < 2 and fcc > goal
            print("FCC lower and target upper (units 1e-6)", int(10**6*fcc), ceil(10**6*goal))
    # Upper counts remain covered even at the next rounded-up geometric threshold.
    span = Q("10.01")
    aa = Q(".784018")
    assert span + R0 == Q("46.11")
    assert all(q <= k for q, k in zip(table(aa, span), n))
    assert len(table(aa, span)) == len(n)
    print("W=10.01 exact mass cap", float(min(caps)[0]*span/W))
    print("original failed slots target counts", n[11], n[38])
    for lo, hi in [("1.58", "1.62"), ("1.90", "1.94"), ("2.32", "2.38"),
                   ("1", "5"), ("5", "35.9"), ("35.92", "35.94"),
                   ("35.94", "35.96"), ("35.96", "35.98"), ("35.98", "36")]:
        sub = [(m, t) for t, m in zip(ends, masses[1:first]) if Q(lo) <= t-h < t <= Q(hi)]
        peak, where = max((3*m/(4*lower*(t**3-(t-h)**3)), t) for m, t in sub)
        print("ramp block, mass, peak density (approx), end", lo, hi,
              float(sum(m for m, _ in sub)), float(peak), float(where))
    print("mean over radius 36 (approx)", float(sum(masses[:first])*3/(4*lower*36**3)))


def direction(x, y, pole):
    assert pole in (-1, 1)
    s, f = S*S, x*x+y*y
    u, v, w, m = 2*S*x, 2*S*y, (s - f)*pole, s + f
    assert u*u + v*v + w*w == m*m and m > 0
    return u, v, w, m


def minimum(p, q, dot, den):
    """Return numerator and denominator of the min squared distance in tick^2."""
    if p[0] < q[0]:
        p, q = q, p
    r = p[0]
    if r*dot <= q[0]*den:
        s = q[0]
        side = 0
    elif r*dot >= q[1]*den:
        s = q[1]
        side = 2
    else:
        return r*r*(den-dot)*(den+dot), den*den, 1
    return (r*r+s*s)*den-2*r*s*dot, den, side


def sweep(x, y, pole, count, bounds, limit):
    # Midpoint distance < B implies all three cell indices differ by at most 1.
    radius = units(B)
    threshold = (2*radius)**2
    box = {}
    offsets = tuple(product((-1, 0, 1), repeat=3))
    small = (2*units(Q(".838863")))**2
    near2 = incident0 = incident1 = 0
    adjacent = near = equal = short = hits = 0
    branches = [0, 0, 0]
    best = units(Q("0.85"))**2
    div, who = 1, None
    i = -1
    for label, (nn, bounds_i) in enumerate(zip(count, bounds)):
        ri = sum(bounds_i)
        for _ in range(nn):
            i += 1
            u, v, w, d = direction(int(x[i]), int(y[i]), int(pole[i]))
            f = 2*d*radius
            k = u*ri//f, v*ri//f, w*ri//f
            for di, dj, dk in offsets:
                guests = box.get((k[0]+di, k[1]+dj, k[2]+dk))
                if guests is None:
                    continue
                adjacent += len(guests)
                for a, b, c, e, rj, j, other in guests:
                    dot, den = u*a+v*b+w*c, d*e
                    test = (ri*ri+rj*rj-threshold)*den - 2*ri*rj*dot
                    if test >= 0:
                        equal += int(test == 0)
                        continue
                    near += 1
                    near2 += test + (threshold-small)*den < 0
                    incident0 += (j == 0)
                    incident1 += (j == 1 or i == 1)
                    num, denom, side = minimum(bounds_i, bounds[other], dot, den)
                    branches[side] += 1
                    short += num < units785*denom
                    if num*div <= best*denom:
                        if num*div < best*denom:
                            hits = 0
                            best, div = num, denom
                            who = (j, i, other, label, side)
                        hits += 1
            box.setdefault(k, []).append((u, v, w, d, ri, i, label))
    assert i+1 == len(x) and who is not None
    assert Q("0.85") < B - Q(".0202")
    ans = Q(best, div*TICK**2)
    assert best >= units(A)**2 * div
    print("points, pairs, cells", i+1, i*(i+1)//2, len(box))
    print("same or adjacent, midpoint < .884, equal", adjacent, near, equal)
    print("minimizer lower/interior/upper", *branches)
    print("midpoint < .838863", near2)
    assert count[0] == 14
    # When 0 is replaced by 1: remove edges at 0 and add edges at 1
    # other than (0,1), plus the single new coincident pair.
    # The two original shell points have equal radii at their midpoints.
    u, v, w, d = direction(int(x[0]), int(y[0]), int(pole[0]))
    a, b, c, e = direction(int(x[1]), int(y[1]), int(pole[1]))
    close01 = 2*sum(bounds[0])**2*(d*e-u*a-v*b-w*c) < threshold*d*e
    print("duplicate 1 at 0: near, failures", near-incident0+incident1-close01+1, 1)
    print("strict failures for .785", short)
    print("closest (i,j,slots,branch), multiplicity", who, hits)
    print("minimum squared", ans)
    print("floor(minimum * 1e15)", isqrt(ans.numerator*DIG**2//ans.denominator))
    print("minimum above original count cap", ans > limit**2)
    assert A**2 <= ans < Q(".785")**2
    return ans


units785 = units(Q(".785"))**2


def controls():
    n = 0
    for p, q, co in product([(2, 9), (7, 7), (3, 4), (10, 12)],
                            [(4, 8), (2, 10), (7, 7), (10, 12)],
                            (Q(-1), Q(0), Q(1, 3), Q(3, 5), Q(9, 10), Q(1))):
        a, b, _ = minimum(p, q, co.numerator, co.denominator)
        values = []
        for edge, other in [(p, q), (q, p)]:
            for r in edge:
                s = min(max(other[0], r*co), other[1])
                values.append(r*r + s*s - 2*co*r*s)
        assert Q(a, b) == min(values)
        n += 1
    u, v, w, d = direction(5, -9, -1)
    xx = u*u+v*v+w*w
    slot = (units(Q(1)), units(Q("1.02")))
    assert minimum(slot, slot, xx, d*d)[0] == 0
    assert Q(*minimum(slot, slot, -xx, d*d)[:2]) == 4*TICK**2
    print("edge controls", n, "duplicate and antipode OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Needs assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path("."))
    args = ap.parse_args()
    controls()
    cert, X, Y, P, N = inputs(args.root)
    intervals, cap = slots(cert, N)
    print("max |X| and |Y|", max(abs(int(X.min())), int(X.max())), max(abs(int(Y.min())), int(Y.max())))
    m2 = sweep(X, Y, P, N, intervals, cap)
    assert cap**2 < m2 < Q(".784018")**2
    print("VALID")
