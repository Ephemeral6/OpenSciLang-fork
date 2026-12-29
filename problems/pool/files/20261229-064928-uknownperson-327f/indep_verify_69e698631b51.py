#!/usr/bin/env python3
"""Independent verification of pool/legacy-69e698631b51 (entropy-16ffb7d6d57f).

Heller, Ori, Serantes, Phys. Rev. X 15, 041022 (2025), DOI: 10.1103/qlsv-gp22.
Pure Python stdlib (cmath, math, fractions, json, urllib.request) + sympy trig check.
Single-threaded, < 3 s runtime. Does NOT execute upstream scripts.
"""
from __future__ import annotations

import cmath
import json
import math
import urllib.request
from fractions import Fraction as F

import sympy as sp

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def area19(dphi: float, dt: float, mu: float, delta: float, n: int = 0):
    p = 2.0 * math.pi * n - dphi if n else dphi
    s = cmath.sqrt(mu)
    arg = (2.0 / (mu * delta * delta)) * (cmath.cosh(p * s) - cmath.cosh(dt * s))
    return cmath.log(arg), arg


def arg17(dphi: float, dt: float, delta: float) -> float:
    return (4.0 / (delta * delta)) * math.sin(0.5 * (dt + dphi)) * math.sin(0.5 * (dt - dphi))


def check_admissible(dphi: float, dt: float, mu: float, delta: float) -> str:
    if not all(math.isfinite(v) for v in (dphi, dt, mu, delta)):
        return "reject: nonfinite"
    if not (0.0 < delta < 1.0):
        return "reject: delta"
    if mu < -1.0 or mu == 0.0:
        return "reject: mu"
    if not (0.0 < dphi < 2.0 * math.pi):
        return "reject: dphi"
    if not (0.0 <= dt < min(dphi, 2.0 * math.pi - dphi)):
        return "reject: Eq.(20)"
    return "accept"


def btz_s_over_c(dphi: float, mu: float, delta: float) -> tuple[float, int]:
    if check_admissible(dphi, 0.0, mu, delta) != "accept" or mu <= 0.0:
        raise ValueError("inadmissible BTZ input")
    s = math.sqrt(mu)

    def length(ang: float) -> float:
        y = s * ang
        return y + 2.0 * (math.log(-math.expm1(-y)) - math.log(s) - math.log(delta))

    a0 = length(dphi)
    a1 = length(2.0 * math.pi - dphi) + 2.0 * math.pi * s
    return min(a0, a1) / 6.0, (0 if a0 <= a1 else 1)


def main() -> None:
    print("=== 1. CROSSREF METADATA ===")
    try:
        cr = json.loads(
            urllib.request.urlopen(
                urllib.request.Request("https://api.crossref.org/works/10.1103/qlsv-gp22", headers=UA),
                timeout=20,
            )
            .read()
            .decode("utf-8")
        )["message"]
        print(
            f"  title={cr.get('title', [''])[0]}, container={cr.get('container-title', [''])[0]}, "
            f"vol={cr.get('volume')}, page={cr.get('page')}, published={cr.get('published')}, update-to={cr.get('update-to')}"
        )
    except Exception as e:
        print(f"  Crossref error: {type(e).__name__}: {e}")

    print("\n=== 2. SYMBOLIC TRIG IDENTITY: Eq.(19)|_{mu=-1} vs Eq.(17) ===")
    dphi, dt, delta = sp.symbols("dphi dt delta", real=True, positive=True)
    arg19_sym = sp.simplify((2 / (-delta**2)) * (sp.cos(dphi) - sp.cos(dt)))
    arg17_sym = sp.simplify((4 / delta**2) * sp.sin((dt + dphi) / 2) * sp.sin((dt - dphi) / 2))
    print(f"  arg19 + arg17 = {sp.simplify(sp.trigsimp(arg19_sym + arg17_sym))}")
    assert sp.simplify(sp.trigsimp(arg19_sym + arg17_sym)) == 0
    for dp_v, dt_v in ((math.pi / 2, 0.0), (math.pi, 0.3), (1.0, 0.5), (1.0, 1.5)):
        a, a19 = area19(dp_v, dt_v, -1.0, 1e-3)
        a17 = arg17(dp_v, dt_v, 1e-3)
        print(f"  dphi={dp_v:.4f}, dt={dt_v:.4f}: arg19/arg17={a19.real/a17:.12f}, Im(A19)/pi={a.imag/math.pi:.6f}")

    print("\n=== 3. IMAGINARY OFFSET & VACUUM HALF-CIRCLE ===")
    G = F(1, 7)
    c = F(3, 2) / G
    print(f"  G=1/7: 1/(4G)={F(1,4)/G}, c/6={c/6}, equal={F(1,4)/G == c/6}")
    for N in (1000, 2000):
        argq = 4 * N * N
        _, a19 = area19(math.pi, 0.0, -1.0, 1.0 / N)
        print(f"  N={N}: exact=4N^2={argq}, Eq19={a19.real:.6f}, S/c={math.log(argq)/6.0:.12f}")
    print(f"  arg ratio={F(4*2000**2, 4*1000**2)}, dS/c={math.log(4)/6.0:.15f}, ln(2)/3={math.log(2)/3.0:.15f}")
    assert 4 * 65535 * 65535 < (1 << 64)
    print(f"  Rattle bound 4*65535^2={4*65535*65535} < 2^64: PASS")

    print("\n=== 4. BTZ mu=1 CROSSOVER dphi* (EXACT CLOSED FORM & BISECTION) ===")
    dp_closed = math.log(0.5 * (math.exp(2.0 * math.pi) + 1.0))
    for dlt in (1e-2, 1e-3, 1e-4):
        lo, hi = math.pi, 2.0 * math.pi - 1e-9
        f = lambda x: 2.0 * (math.log(math.sinh(0.5 * x)) - math.log(math.sinh(0.5 * (2.0 * math.pi - x)))) - 2.0 * math.pi
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if f(mid) < 0.0:
                lo = mid
            else:
                hi = mid
        print(f"  delta={dlt:.0e}: bisect={lo:.12f}, closed={dp_closed:.12f}, /(2pi)={lo/(2*math.pi):.12f}")
    assert btz_s_over_c(1.9 * math.pi, 1.0, 1e-3)[1] == 1
    print("  dphi=1.9*pi, mu=1 -> dominant n=1 [PASS]")

    print("\n=== 5. FIXED T*a=1e-3, TWO SYSTEM SIZES ===")
    Ta = 1e-3
    for x in (0.25, 0.5, 0.9):
        vals = []
        for N in (2000, 4000):
            mu = (2.0 * math.pi * Ta * N) ** 2
            sc, dom = btz_s_over_c(2.0 * math.pi * x, mu, 1.0 / N)
            vals.append(sc)
            print(f"  x={x:.2f}, R/a={N}, mu={mu:.6f}, S/c={sc:.9f}, dom_n={dom}")
        print(f"    dS/c={vals[1]-vals[0]:.9f}")

    print("\n=== 6. ADMISSIBILITY CHECKS ===")
    for case in [
        (math.pi, 0.0, 1.0, 1e-3),
        (1.0, 1.0, 1.0, 1e-3),
        (1.0, 0.2, -1.5, 1e-3),
        (1.0, 0.2, 0.0, 1e-3),
        (7.0, 0.0, 1.0, 1e-3),
        (1.0, 0.0, 1.0, 0.0),
        (5.5, 0.9, 1.0, 1e-3),
    ]:
        print(f"  {case} -> {check_admissible(*case)}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
