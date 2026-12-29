#!/usr/bin/env python3
"""Independent verification of legacy-f86ca6245087 (shallow-0e641e426151).

Verifies from first principles using exact fractions.Fraction + float checks + Crossref:
  1. Crossref metadata for 10.5772/geet.20260020.
  2. Lake-at-rest (flat bed, h=const, q=0) preserved for 20 steps (reflect & periodic).
  3. All-wet 1-step exact negative-depth counterexample (n=20, dx=1/20, dt=1/10000,
     cell 10 h=1/1000, cell 9 q=-1, cell 11 q=+1 -> h^1[10]=-1/1000, CFL<0.009).
  4. Sloping still-water test B (H0=1/2, alpha=1, n=50, dt=1/10000, exact Fraction).
  5. Dry-bed dam break (hL=1, hR=0, n=20, dx=1/20, dt=1/10000, g=981/100) steps 1-5
     plus grid scan (n in {50,100,200}, dt in {1e-4,1e-5}, hR in {0,0.5}) & wet-wet
     step-limit runs (n=200, n=50) & regularized velocity eps scan.
  6. Linearized von Neumann FTCS amplification |G+-| = sqrt(1 + lambda^2 sin^2 theta).
  7. Table 2 efficiency ratios (500/11, 25000/3, 5000/13) vs (45, 833, 384).
Single-threaded, pure Python stdlib. Never executes upstream code.
"""
from __future__ import annotations

import json
import math
import urllib.request
from fractions import Fraction as F

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}
G_EX = F(981, 100)


def step_exact(h, q, dt, dx, g, bc="reflect"):
    n = len(h)
    u = [qi / hi if hi != 0 else F(0) for qi, hi in zip(q, h)]
    flux = [qi * ui + g * hi * hi / 2 for qi, ui, hi in zip(q, u, h)]
    if bc == "periodic":
        qe = [q[-1]] + list(q) + [q[0]]
        fe = [flux[-1]] + list(flux) + [flux[0]]
    else:
        qe = [-q[0]] + list(q) + [-q[-1]]
        fe = [flux[0]] + list(flux) + [flux[-1]]
    r = dt / (2 * dx)
    hn = [h[i] - r * (qe[i + 2] - qe[i]) for i in range(n)]
    qn = [q[i] - r * (fe[i + 2] - fe[i]) for i in range(n)]
    return hn, qn


def step_float(h, q, dt, dx, g=9.81, eps=None):
    n = len(h)
    if eps is None:
        u = [qi / hi if hi != 0.0 else 0.0 for qi, hi in zip(q, h)]
    else:
        u = [qi * hi / (hi * hi + eps) for qi, hi in zip(q, h)]
    flux = [qi * ui + 0.5 * g * hi * hi for qi, ui, hi in zip(q, u, h)]
    qe = [-q[0]] + q + [-q[-1]]
    fe = [flux[0]] + flux + [flux[-1]]
    r = dt / (2.0 * dx)
    hn = [h[i] - r * (qe[i + 2] - qe[i]) for i in range(n)]
    qn = [q[i] - r * (fe[i + 2] - fe[i]) for i in range(n)]
    return hn, qn


def main() -> None:
    print("=== 1. CROSSREF METADATA ===")
    try:
        cr = json.loads(
            urllib.request.urlopen(
                urllib.request.Request("https://api.crossref.org/works/10.5772/geet.20260020", headers=UA),
                timeout=20,
            )
            .read()
            .decode("utf-8")
        )["message"]
        print(
            f"  Crossref: {cr.get('title', [''])[0]}, published={cr.get('published')}, update-to={cr.get('update-to')}"
        )
    except Exception as e:
        print(f"  Crossref note: {type(e).__name__}: {e}")

    print("\n=== 2. LAKE-AT-REST (20 STEPS, EXACT RATIONAL) ===")
    dx, dt = F(1, 50), F(1, 10000)
    for bc in ("reflect", "periodic"):
        h, q = [F(1)] * 50, [F(0)] * 50
        for _ in range(20):
            h, q = step_exact(h, q, dt, dx, G_EX, bc=bc)
        assert all(x == 1 for x in h) and all(x == 0 for x in q)
        print(f"  {bc:8s}: n=50, 20 steps flat bed h=1, q=0: max|h-1|=0, max|q|=0 [PASS]")

    print("\n=== 3. ALL-WET 1-STEP NEGATIVE-DEPTH COUNTEREXAMPLE ===")
    dx20 = F(1, 20)
    hw, qw = [F(1)] * 20, [F(0)] * 20
    hw[10] = F(1, 1000)
    qw[9], qw[11] = F(-1), F(1)
    cfl0 = max(abs(float(qi / hi)) + math.sqrt(9.81 * float(hi)) for hi, qi in zip(hw, qw)) * float(dt / dx20)
    hw1, qw1 = step_exact(hw, qw, dt, dx20, G_EX)
    assert hw1[10] == F(-1, 1000) and cfl0 < 0.009
    print(f"  Initial max CFL={cfl0:.6f} (< 0.009), step 1 h[10]={hw1[10]} ({float(hw1[10]):+.6f})")

    print("\n=== 4. TEST B: SLOPING FREE-SURFACE (H0=1/2, alpha=1, n=50, dt=1/10000) ===")
    H0, alpha = F(1, 2), F(1)
    xs = [(i + F(1, 2)) * dx for i in range(50)]
    hb = [max(F(0), H0 - alpha * x) for x in xs]
    qb = [F(0)] * 50
    _, qb1 = step_exact(hb, qb, dt, dx, G_EX)
    cf = dt * G_EX * alpha * hb[10]
    assert qb1[10] == cf
    print(f"  cell 10: h={hb[10]}, q1={qb1[10]} ({float(qb1[10]):.8f}), dt*g*alpha*h={cf} (match={qb1[10]==cf})")
    print(f"  max|q1| over domain = {float(max(abs(v) for v in qb1)):.8f}")

    print("\n=== 5. DRY-BED DAM BREAK C-EXACT (n=20, dx=1/20, dt=1/10000, g=981/100) ===")
    for hR in (F(0), F(1, 2)):
        hd = [F(1)] * 10 + [hR] * 10
        qd = [F(0)] * 20
        print(f"  hR={hR}:")
        for k in range(1, 6):
            hd, qd = step_exact(hd, qd, dt, dx20, G_EX)
            m = min(hd)
            im = hd.index(m)
            extra = f", cell10 q={qd[10]} ({float(qd[10]):.6f})" if (hR == 0 and k == 1) else ""
            print(f"    step {k}: min h={float(m):.6e} at cell {im} (neg={m < 0}){extra}")

    print("\n=== 6. GRID SCAN & REGULARIZED VELOCITY EPS SCAN (FLOAT) ===")
    for n in (50, 100, 200):
        dxf = 1.0 / n
        for dtf in (1e-4, 1e-5):
            hf = [1.0 if (i + 0.5) * dxf < 0.5 else 0.0 for i in range(n)]
            qf = [0.0] * n
            neg = None
            for k in range(1, int(round(0.1 / dtf)) + 1):
                hf, qf = step_float(hf, qf, dtf, dxf)
                if min(hf) < 0.0:
                    neg = (k, min(hf), hf.index(min(hf)))
                    break
            print(f"  dry  n={n:3d} dt={dtf:g}: first_neg={neg}")
    for eps in (1e-20, 1e-12, 1e-6, 1e-4, 1e-2):
        hf = [1.0 if (i + 0.5) / 50.0 < 0.5 else 0.0 for i in range(50)]
        qf = [0.0] * 50
        neg = None
        for k in range(1, 1001):
            hf, qf = step_float(hf, qf, 1e-4, 1.0 / 50.0, eps=eps)
            if min(hf) < 0.0:
                neg = (k, min(hf), hf.index(min(hf)))
                break
        print(f"  eps={eps:g} (n=50, dt=1e-4, <=1000 steps): first_neg={neg}")

    print("\n=== 7. WET-WET DAM BREAK (hL=1, hR=0.5, FLOAT) ===")
    for n, tmax in ((200, 1.0), (50, 2.0)):
        dxf = 1.0 / n
        dtf = 1e-4
        hf = [1.0] * (n // 2) + [0.5] * (n - n // 2)
        qf = [0.0] * n
        first_neg = None
        hmin_01, hmax_01 = 1e9, -1e9
        for k in range(1, int(round(tmax / dtf)) + 1):
            hf, qf = step_float(hf, qf, dtf, dxf)
            if k <= int(round(0.1 / dtf)):
                hmin_01 = min(hmin_01, min(hf))
                hmax_01 = max(hmax_01, max(hf))
            if min(hf) <= 0.0:
                first_neg = (k, min(hf), hf.index(min(hf)))
                break
        print(
            f"  n={n:3d} (dt=1e-4): first h<=0 at step {first_neg[0]} (cell {first_neg[2]}, min h={first_neg[1]:.3e}); "
            f"t<=0.1 range [{hmin_01:.6f}, {hmax_01:.5f}]"
        )

    print("\n=== 8. VON NEUMANN AMPLIFICATION & TABLE 2 RATIOS ===")
    for lam in (0.0157, 0.0626, 0.5, 1.0):
        g_num = max(abs(1.0 - 1j * lam * math.sin(math.pi * j / 3600.0)) for j in range(3601))
        g_ex = math.sqrt(1.0 + lam * lam)
        print(f"  lam={lam:6.4f}: max|G|={g_num:.12f}, sqrt(1+lam^2)={g_ex:.12f}")
    for lbl, num, den, tab in [("Dam break", 500, 11, 45), ("Circular wave", 25000, 3, 833), ("Tsunami on slope", 5000, 13, 384)]:
        print(f"  Table 2 {lbl:16s}: {num}/{den} = {num/den:.2f} vs printed {tab}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
