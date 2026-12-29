"""Optimal constant factor with arbitrary cutoff distribution in a fixed interval."""
from fractions import Fraction as F
from pathlib import Path
import json
import argparse
from math import ceil

def ratio_bound(k, q, n):
    # K >= q S_n/(S_n-1) iff normalized weights 1, q, ..., q^(n-1)
    # provide sufficient lattice intensity.
    s = sum(q**j for j in range(n))
    return k*(s-1) >= q*s


def viable(k, g, n):
    if g <= 1 or k <= 1 or n < 2:
        return False
    return ratio_bound(k, k/g, n)


def pi_atan(inv, n):
    return sum(F((-1)**j, (2*j+1)*inv**(2*j+1)) for j in range(n))


def k_bounds(z, d, c, a):
    # Alternating Machin series; verify a rational enclosure for sqrt(2) by squaring.
    lo = F("1.41421356237309504880168872420969807856")
    hi = lo + F(1,10**38)
    assert lo**2 < 2 < hi**2
    pi1 = 16*pi_atan(5,24)-4*pi_atan(239,25)
    pi2 = 16*pi_atan(5,25)-4*pi_atan(239,24)
    scale = 4*c**3/(a**3*z*d)
    return lo*pi1*scale, hi*pi2*scale


def bracket(k0, k1, n):
    # Each feasible endpoint uses the smaller K, each infeasible one the larger.
    tick = 10**12
    l, u = tick, 2*tick
    assert viable(k0,F(u,tick),n)
    while u-l > 1:
        mid = (l+u)//2
        if viable(k0,F(mid,tick),n):
            u=mid
        else:
            l=mid
    assert not viable(k1,F(l,tick),n)
    return l,u


def run(root):
    c = json.loads((root / "problems/crystals/files/20261227-031208-gavinnull-13c8/cert-R36.json").read_text())
    z = F(c["lam"])/(1-F(29999,10**12))
    d = F(c["D"])
    w = F("9.9")
    for a in map(F, (".784",".82",".84",".85",".86",".87",".88")):
        lo,hi = k_bounds(z,d,F(".999956829463"),a)
        n = 1+w//a
        l,u = bracket(lo,hi,n)
        print(float(a), n, round(float(lo),9), "g bracket x1e12", l,u,
              "flat cutoff g", round(float(w/(w-a)),9))
        assert viable(lo, w/(w-a), n)
        assert n == 1 + int(w/a)
    # Equality for two radii and K=2 requires g=2.
    assert not viable(F(2),F("1.9999999"),2) and viable(F(2),F(2),2)
    print("two-cut boundary OK")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path("."))
    run(ap.parse_args().root)
