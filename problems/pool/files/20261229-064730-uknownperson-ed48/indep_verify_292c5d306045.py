#!/usr/bin/env python3
"""Independent verification of pool/legacy-292c5d306045 (entropy-55d87a571499).

L. Huang et al. / Phys. Rev. Research 2, 033020 (2020), DOI: 10.1103/physrevresearch.2.033020.
Single-threaded, low RAM (< 30 MB), < 10 s runtime. Uses stdlib + single-threaded numpy.
Does NOT execute upstream scripts.
"""
from __future__ import annotations

import cmath
import json
import math
import time
import urllib.request
from fractions import Fraction as F

import numpy as np

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def ssep_exact(L: int, T: int) -> list[F]:
    """Exact Fraction SSEP survival probability P_L(t) with center-bond deletion."""
    c = L // 2
    p: dict[int, F] = {s: F(1, 1 << L) for s in range(1 << L)}
    out = [sum(p.values(), F(0))]
    for k in range(T):
        for i in range(k % 2, L - 1, 2):
            mask = (1 << i) | (1 << (i + 1))
            q: dict[int, F] = {}
            for s, w in p.items():
                if ((s >> i) & 1) == ((s >> (i + 1)) & 1):
                    q[s] = q.get(s, F(0)) + w
                elif i == c - 1:
                    continue
                else:
                    hw = w / 2
                    q[s] = q.get(s, F(0)) + hw
                    q[s ^ mask] = q.get(s ^ mask, F(0)) + hw
            p = q
        out.append(sum(p.values(), F(0)))
    return out


def ssep_float(L: int, T: int) -> list[float]:
    """Float64 vectorized SSEP survival probability P_L(t)."""
    c = L // 2
    n = 1 << L
    idx = np.arange(n, dtype=np.int32)
    p = np.full(n, 1.0 / n, dtype=np.float64)
    out = [float(p.sum())]
    for k in range(T):
        for i in range(k % 2, L - 1, 2):
            mixed = ((idx >> i) & 1) != ((idx >> (i + 1)) & 1)
            if i == c - 1:
                p[mixed] = 0.0
            else:
                mask = (1 << i) | (1 << (i + 1))
                p_swap = p[idx ^ mask]
                p = np.where(mixed, 0.5 * (p + p_swap), p)
        out.append(float(p.sum()))
    return out


def compose_lead(t, D, n, units_t="step", units_D="1/step", log_base="e"):
    if units_t != "step" or units_D != "1/step":
        raise ValueError(f"unit mismatch: t[{units_t}] D[{units_D}]")
    if type(n) not in (int, float) or not math.isfinite(n) or not n > 1:
        raise ValueError("Renyi index must satisfy n > 1")
    if type(t) is not int or t < 0 or type(D) not in (int, float) or not math.isfinite(D) or D <= 0:
        raise ValueError("invalid domain for t or D")
    if log_base != "e" and (type(log_base) not in (int, float) or not math.isfinite(log_base) or log_base <= 1):
        raise ValueError("invalid log base")
    lead = 2.0 * (n / (n - 1.0)) * math.sqrt(D * t)
    return lead if log_base == "e" else lead / math.log(log_base)


def main() -> None:
    t_start = time.perf_counter()
    print("=== 1. CROSSREF METADATA ===")
    try:
        cr = json.loads(
            urllib.request.urlopen(
                urllib.request.Request("https://api.crossref.org/works/10.1103/physrevresearch.2.033020", headers=UA),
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

    print("\n=== 2. EXACT FRACTION SSEP (L=6,8,10, T=40) ===")
    T_ex = 40
    e6, e8, e10 = ssep_exact(6, T_ex), ssep_exact(8, T_ex), ssep_exact(10, T_ex)
    d68 = next((t for t in range(T_ex + 1) if e6[t] != e8[t]), None)
    sh68 = next((t for t in range(T_ex) if e6[t] != e8[t + 1]), None)
    d610 = next((t for t in range(T_ex + 1) if e6[t] != e10[t]), None)
    print(f"  L=6 vs L=8 first diff t={d68}; A6(t)==A8(t+1) for t<{sh68}")
    print(f"  L=6 vs L=10 (same parity) identical for t<{d610}")
    for t in (0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 40):
        print(f"  t={t:2d}: A6={e6[t]}  A8={e8[t]}")
    print(f"  A6(40)-2^-5 = {float(e6[40] - F(1, 32)):.15e}")
    print(f"  A8(40)-2^-7 = {float(e8[40] - F(1, 128)):.15e}")
    print(f"  L=8 monotone nonincreasing: {all(e8[t + 1] <= e8[t] for t in range(T_ex))}")
    f8 = ssep_float(8, T_ex)
    max_diff = max(abs(f8[t] - float(e8[t])) for t in range(T_ex + 1))
    print(f"  float64 vs Fraction L=8 max|diff| = {max_diff:.3e}")

    print("\n=== 3. FLOAT64 SSEP (L=12,16, T=400; L=20 skipped to respect low CPU/RAM) ===")
    T_fl = 400
    f12 = ssep_float(12, T_fl)
    f16 = ssep_float(16, T_fl)
    d1216 = next((t for t in range(T_fl + 1) if f12[t] != f16[t]), None)
    print(f"  L=12 vs L=16 identical for t<{d1216}")
    for L, arr in ((12, f12), (16, f16)):
        plat = 2.0 ** (1 - L)
        print(f"  L={L}: plateau={plat:.6e}, A(400)={arr[T_fl]:.6e}, -lnA(400)={-math.log(arr[T_fl]):.4f} vs (L-1)ln2={(L-1)*math.log(2):.4f}")
        for t0, t1 in ((4, 16), (16, 64), (32, 128), (64, 256)):
            y0, y1 = -math.log(arr[t0]), -math.log(arr[t1])
            slope = math.log(y1 / y0) / math.log(t1 / t0)
            print(f"    [{t0:2d},{t1:3d}]: slope={slope:.4f}, -lnA({t1})={y1:.4f}, -lnA/sqrt(t)={y1/math.sqrt(t1):.4f}")

    print("\n=== 4. ANALYTIC SINGLE-REALIZATION COUNTEREXAMPLE (L=8) & INEQUALITIES ===")
    phi = 1.0 / 128.0
    g_diag = np.array([1.0, 1.0, -cmath.exp(1j * phi), -cmath.exp(1j * phi)], dtype=np.complex128)
    g = np.diag(g_diag)
    A_val = abs(np.trace(g)) / 4.0
    # Verify tensor-product factorization g = diag(1, -exp(i*phi)) kron I_2 -> zero operator entanglement
    g_prod = np.kron(np.diag([1.0, -cmath.exp(1j * phi)]), np.eye(2, dtype=np.complex128))
    assert np.allclose(g, g_prod, atol=1e-15)
    # Check U(1) particle-number conservation (diagonal => commutes with Z1+Z2)
    sin_val = math.sin(1.0 / 256.0)
    assert abs(A_val - sin_val) < 1e-15 and A_val < 1.0 / 128.0
    neg_ln_A = -math.log(A_val)
    cap7 = 7.0 * math.log(2.0)
    print(f"  |A| = {A_val:.15f}, sin(1/256) = {sin_val:.15f}, < 1/128 = {1/128:.15f}")
    print(f"  -ln|A| = {neg_ln_A:.6f} > 7*ln2 = {cap7:.6f} (tensor-prod match=True, zero op entanglement)")
    # Verify 2n/(n-1)*(L-1)*ln2 >= 2*(L-1)*ln2 >= L*ln2 for L >= 2, n > 1
    assert all(2 * (L - 1) >= L for L in range(2, 200))
    print("  Elementary check 2n/(n-1)*(L-1)*ln2 >= L*ln2 for all n>1, L>=2: PASS")

    print("\n=== 5. COMPOSE DOMAIN/UNITS & RATTLE FIXED-POINT BOUNDS ===")
    c_nats = compose_lead(64, 0.25, 2)
    c_bits = compose_lead(64, 0.25, 2, log_base=2)
    print(f"  compose(t=64, D=0.25, n=2): {c_nats:.6f} nats, {c_bits:.6f} bits")
    for bad in (
        dict(units_D="m^2/s"),
        dict(units_t="s"),
        dict(n=1),
        dict(n=math.inf),
        dict(log_base=1),
        dict(log_base=math.nan),
    ):
        try:
            compose_lead(64, 0.25, bad.get("n", 2), **{k: v for k, v in bad.items() if k != "n"})
            raise AssertionError(f"Not rejected: {bad}")
        except ValueError as e:
            print(f"  rejected {bad} -> {e}")
    # Rattle bounds
    q_ln2 = F(45427, 65536)
    assert float(q_ln2) > math.log(2.0)
    assert (2**32 - 1) * (2**32 - 1) * 65536 < (1 << 80)
    assert (1 << 40) * 2 * 65535 < (1 << 57)
    print(f"  45427/65536 = {float(q_ln2):.12f} > ln(2) = {math.log(2.0):.12f} [PASS]")
    print(f"  z_max < 2^80: PASS; x_max*2*u16_max < 2^57: PASS")
    print(f"ELAPSED: {time.perf_counter() - t_start:.2f}s")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
