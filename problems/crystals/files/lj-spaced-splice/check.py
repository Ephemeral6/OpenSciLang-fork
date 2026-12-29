"""Exact checks on the packed witness. No numerical search code is imported."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from itertools import product
from math import ceil, isqrt
from pathlib import Path
import zipfile

import numpy as np

C = F("0.999956829463")
START = F("36.1")
STEP = F("0.9")
LENGTH = 12
RATIO = F(5, 4)
T = 2 * 10**15
S = 2**24
ETA = F(29999, 10**12)


def ticks(q):
    n = T*q
    assert n.denominator == 1
    return int(n)


def cube(n):
    """Floor cube root; validate final enclosure using integers."""
    assert n > 0
    u = 1 << ((n.bit_length()+2)//3)
    while True:
        v = (2*u + n//(u*u))//3
        if v >= u:
            break
        u = v
    assert u**3 <= n < (u+1)**3
    return u


def enclose_one(lo, hi, degree, count):
    assert 0 < lo < hi and count >= 1
    a, b = ticks(lo), ticks(hi)
    x, y = a**degree, b**degree
    assert degree in (2, 3)
    root = isqrt if degree == 2 else cube
    for j in range(1, count):
        rhs = (count-j)*x + j*y
        mid = root(rhs//count)
        assert count*mid**degree <= rhs < count*(mid+1)**degree
        yield a, mid+1
        a = mid
    yield a, b


def enclose_group(group):
    """Adjacent ramps share equal-mass quantiles in squared radius."""
    assert all(x[1] == y[0] for x,y in zip(group, group[1:]))
    total = sum(x[2] for x in group)
    n = ceil(total)
    assert 0 < total <= n
    if len(group) == 1:
        yield from enclose_one(group[0][0], group[0][1], 2, n)
        return
    left = ticks(group[0][0])
    row, prefix = 0, F(0)
    for j in range(1,n):
        mass = total*j/n
        while prefix + group[row][2] < mass:
            prefix += group[row][2]
            row += 1
        l,r,w = group[row]
        assert 0 <= mass-prefix <= w
        rad2 = (l*l + (r*r-l*l)*(mass-prefix)/w)*T*T
        cut = isqrt(rad2.numerator//rad2.denominator)
        assert cut*cut <= rad2 < (cut+1)**2
        yield left, cut+1
        left = cut
    yield left, ticks(group[-1][1])


def discrete(z, d, a):
    # pi > 3.14, sqrt(2) > 1.414. Check all step inequalities separately.
    assert 0 < a <= STEP and F("1.414")**2 < 2
    weights = [RATIO**j for j in range(LENGTH)]
    s = sum(weights)
    g = s/(s-1)
    k = F("1.414")*4*F("3.14")*C**3/(z*d*a**3)
    assert k >= g*RATIO
    assert g*(1-1/s) == 1
    print("g", g, "approx", float(g), "K lower (approx)", float(k))
    for j in range(LENGTH):
        f = sum(weights[:j+1])/s
        prev = sum(weights[:j])/s
        assert f == 1/s + RATIO*prev
        assert g*(1-f) + k*prev >= 1
    return g


def intervals(root, width, a, inner=5):
    jf = root / "problems/crystals/files/20261227-031208-gavinnull-13c8/cert-R36.json"
    raw = jf.read_bytes().replace(b"\r\n", b"\n")
    assert sha256(raw).hexdigest() == "2601a52bde32ddd938658b87d876efef6bd7eb57312ea5e13ab1a0dc8370a89c"
    c = json.loads(raw)
    z, d = F(c["lam"])/(1-ETA), F(c["D"])
    h, r = F(c["h"]), F(c["R"])
    assert h == F(".02") and r == 36 and d > 0 and z > 0
    assert width > 0
    g = discrete(z, d, a)
    # One direction per whole shell trial, tilted between two atoms.
    rr = list(map(F, c["radii"]))
    ww = list(map(F, c["weights"]))
    assert len(ww) == len(rr) == 2 and min(ww) > 0 and z*sum(ww) <= 14
    assert 0 < rr[0] < rr[1]
    bins = [(ticks(C*rr[0]),ticks(C*rr[1]))]*14
    groups = []
    assert len(c["ramp_ends"]) == len(c["ramp_coef"]) == 1664
    for b, ac in zip(map(F,c["ramp_ends"]), map(F,c["ramp_coef"])):
        assert rr[-1] <= b-h < b <= r and ac > 0
        piece = (C*(b-h), C*b, z*ac*(2*b-h))
        if groups and C*b <= inner and len(groups[-1]) < width and groups[-1][-1][1] == piece[0]:
            groups[-1].append(piece)
        else:
            groups.append([piece])
    for group in groups:
        bins.extend(enclose_group(group))
    print("ramp groups, ramp points", len(groups), len(bins)-14)
    assert min(l for l,_ in bins) > ticks(F(".974"))
    t = F("35.99")
    end = START + STEP*(LENGTH-1)
    assert t <= r*C < START
    before = len(bins)
    uniform, missing, largest = 0, 0, 0
    w = end - START
    while t < end:
        m = z*d*((t+h)**3-t**3)/(3*C**3)
        nn = ceil(m * (g if t+h > START else 1))
        assert nn >= m and (t+h <= START or nn >= g*m)
        bins.extend(enclose_one(t, t+h, 3, nn))
        plain = ceil(m * (w/(w-a) if t+h > START else 1))
        uniform += plain
        missing += int(plain > nn)
        largest = max(largest, plain-nn)
        t += h
    assert t-h < end <= t
    print("tail points, end, cover", len(bins)-before, end, t)
    print("uniform comparison demand, deficient slots, max deficit", uniform, missing, largest)
    assert all(0 < lo <= hi and lo >= ticks(a) for lo,hi in bins)
    return sorted(bins, key=lambda x:x[0])


def vectors(path):
    with zipfile.ZipFile(path) as z:
        assert sorted(x.filename for x in z.infolist()) == ["X.npy","Y.npy","pole.npy"]
        assert sum(x.file_size for x in z.infolist()) < 8_000_000
    with np.load(path, allow_pickle=False) as a:
        xx, yy, pp = (a[t] for t in ("X", "Y", "pole"))
    assert all(x.ndim == 1 and x.dtype.kind == "i" for x in (xx,yy,pp))
    assert len(xx) == len(yy) == len(pp)
    assert np.all((pp==1) | (pp==-1))
    return xx, yy, pp


def evaluate(r, l, h, dot, den):
    """r >= l. Fix r by homogeneity, then minimize over the other radius."""
    if dot*r <= den*l:
        t = l
    elif dot*r >= den*h:
        t = h
    else:
        return r*r*(den-dot)*(den+dot), den*den, 1
    return (r-t)**2*den + 2*r*t*(den-dot), den, 0 if t == l else 2


def check(bins, points, a):
    count = len(bins)
    assert count == len(points[0])
    assert all(bins[i][0] <= bins[i+1][0] for i in range(count-1))
    maxwidth = max(v-u for u,v in bins)
    print("points, pairs, largest interval width (ticks)", count, count*(count-1)//2, maxwidth)
    cutoff = ticks(a+F(".001"))
    size = cutoff + maxwidth
    nb = tuple(product((-1,0,1),repeat=3))
    grid = {}
    x,y,pole = points
    seen = close = 0
    critical = None
    best, div = cutoff**2, 1
    danger = ticks(a)**2
    enlarged = ticks(a+F('.0001'))**2
    near = [0,0,0]
    fail, near100 = 0, 0
    for i, (lo, hi) in enumerate(bins):
        t, b, s = int(x[i]), int(y[i]), int(pole[i])
        z = t*t+b*b
        xx, yy, zz, m = 2*S*t, 2*S*b, s*(S*S-z), S*S+z
        assert xx*xx + yy*yy + zz*zz == m*m
        ijk = (lo*xx//(size*m), lo*yy//(size*m), lo*zz//(size*m))
        for off in nb:
            adj = grid.get((ijk[0]+off[0], ijk[1]+off[1], ijk[2]+off[2]))
            if adj is None:
                continue
            seen += len(adj)
            for u,v,w,d,l,h,j in adj:
                # By the one-sided projection the optimum fixes the newer radius at lo.
                # Moving the earlier radius back to l costs at most h-l.
                if lo-h >= cutoff:
                    continue
                den, dot = m*d, xx*u+yy*v+zz*w
                if ((lo-l)**2-(cutoff+h-l)**2)*den + 2*lo*l*(den-dot) >= 0:
                    continue
                close += 1
                num, denom, side = evaluate(lo,l,h,dot,den)
                near[side] += 1
                fail += int(num < danger*denom)
                near100 += int(num < enlarged*denom)
                if num*div < best*denom:
                    critical = (j,i,l,h,lo,hi,side,dot,den)
                    best,div = num,denom
        grid.setdefault(ijk,[]).append((xx,yy,zz,m,lo,hi,i))
    print("same or adjacent cells, exact projection candidates",seen,close)
    print("lower, interior, upper", *near)
    print("below target, below target + .0001", fail, near100)
    assert fail == 0 and best >= danger*div
    if critical is None:
        print("all distances at least target + .001")
    else:
        j,i,l,h,r,u,side,top,base = critical
        answer = F(best,div*T*T)
        print("tight pair (zero-based) and case",j,i,side)
        print("enclosed intervals (ticks)", l,h,r,u)
        print("dot", F(top,base))
        print("minimum squared for interval envelopes",answer)
        print("floor of min * 1e15",isqrt(answer.numerator*10**30//answer.denominator))
    return critical


def small_checks():
    # Independently compare against all four edges.
    tested = 0
    for x,y in product([(1,3),(2,5),(6,6),(6,10),(11,13)],repeat=2):
        if x[0] < y[0]:
            x,y = y,x
        for c in map(F,["-1","0","3/4","4/5","1"]):
            brute = []
            for g,k in [(x,y),(y,x)]:
                for r in g:
                    t = min(k[1],max(k[0],c*r))
                    brute.append(r*r+t*t-2*r*t*c)
            a,b,_ = evaluate(x[0],*y,c.numerator,c.denominator)
            assert F(a,b)==min(brute)
            tested += 1
    print("projection controls", tested)
    assert evaluate(T,T,T,1,1)[0] == 0
    assert evaluate(T,T,T,-1,1)[0] == 4*T*T
    for i in range(1,65):
        assert cube(i**3) == i and cube((i+1)**3-1)==i
    print("duplicate, antipode, root boundaries OK")


def main():
    if not __debug__:
        raise RuntimeError("do not disable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("."))
    ap.add_argument("--file",type=Path,default=Path(__file__).with_name("directions.npz"))
    ap.add_argument("--a",type=F,default=F(".86"))
    ap.add_argument("--width",type=int,default=6)
    args = ap.parse_args()
    print("target", args.a, "inner grouping", args.width)
    small_checks()
    bins = intervals(args.root, args.width, args.a)
    print("witness SHA256",sha256(args.file.read_bytes()).hexdigest())
    check(bins,vectors(args.file),args.a)
    print("VALID")


if __name__ == "__main__":
    main()
