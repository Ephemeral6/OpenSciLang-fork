"""Independent verifier for pool/legacy-63ef7db8aa29
(Bianchi et al. 2022, PRX Quantum 3, 030201 — free-fermion ring vs Gaussian w=0).

No local file paths, no bare asserts. Single-threaded friendly (<15 s, <100 MB RAM).
Usage: python verify_entropy_crossover.py
"""
from fractions import Fraction as F
from math import comb, log, pi, sqrt
import numpy as np


def H(n):
    return sum((F(1, k) for k in range(1, n + 1)), F(0))


def s_gn(V, VA, N):
    VA, N = min(VA, V - VA), min(N, V - N)
    VA, N = min(VA, N), max(VA, N)
    if VA == 0:
        return F(0)
    return (
        1
        - F(VA, V) * (1 + V)
        - F(N * VA, V) * H(N - 1)
        + V * H(V - 1)
        + F(VA * (N - V), V) * H(V - N - 1)
        + (VA - V) * H(V - VA)
    )


def gauss_w0(V):
    return sum(comb(V, N) * s_gn(V, V // 2, N) for N in range(V + 1)) / (1 << V)


def eq118(V):
    return (log(2.0) - 0.5) * V - 0.25 + 1.0 / (3.0 * sqrt(2.0 * pi * V)) + 1.0 / (8.0 * V)


def dens(S, V):
    return float(S) / (0.5 * V * log(2.0))


def ring_exact_all(V, chunk=4096):
    # Half-chain particle-hole symmetry S(1-occ) == S(occ) halves work exactly over all 2^V states.
    half = 1 << (V - 1)
    x, k = np.arange(V // 2), np.arange(V)
    ph = np.exp(2j * np.pi * np.outer(x, k) / V) / sqrt(V)
    shifts = np.arange(V)
    tot = 0.0
    for s in range(0, half, chunk):
        e = min(s + chunk, half)
        m = np.arange(s, e, dtype=np.int64)[:, None]
        occ = ((m >> shifts) & 1).astype(np.float64)
        c = np.einsum("ik,bk,jk->bij", ph, occ, ph.conj())
        nu = np.clip(np.linalg.eigvalsh(c), 1e-15, 1.0 - 1e-15)
        tot += float(-(nu * np.log(nu) + (1.0 - nu) * np.log(1.0 - nu)).sum())
    return tot / half


def main():
    print(f"limit 2 - 1/ln2 = {2.0 - 1.0 / log(2.0):.6f}")
    print(f"checks: s_gn(2,1,1)={s_gn(2,1,1)}, s_gn(6,0,3)={s_gn(6,0,3)}")
    rng = np.random.default_rng(2026)
    s_haar = []
    for _ in range(10):
        z = rng.normal(size=(2, 2000, 8, 4))
        q, _ = np.linalg.qr(z[0] + 1j * z[1])
        q = q[:, :4, :]
        c = q @ q.conj().transpose(0, 2, 1)
        nu = np.clip(np.linalg.eigvalsh(c), 1e-15, 1.0 - 1e-15)
        s_haar.append(-(nu * np.log(nu) + (1.0 - nu) * np.log(1.0 - nu)).sum(-1))
    s_haar = np.concatenate(s_haar)
    exact_844 = float(s_gn(8, 4, 4))
    se = s_haar.std() / sqrt(len(s_haar))
    print(f"Haar(8,4,4): {s_haar.mean():.5f} +/- {se:.5f} vs exact {exact_844:.5f} (z={(s_haar.mean()-exact_844)/se:+.2f})")

    print("V  | ring_enum | inset_fit | gauss_w0  | eq118     | ring-gauss")
    for V in (8, 12, 16, 20):
        rv = dens(ring_exact_all(V), V)
        fv = 0.5378 - 0.23 / (V ** 1.96)
        gv = dens(gauss_w0(V), V)
        ev = dens(eq118(V), V)
        print(f"{V:2d} | {rv:9.5f} | {fv:9.5f} | {gv:9.5f} | {ev:9.5f} | {rv - gv:+.5f}")
    for V in (32, 34, 36):
        fv = 0.5378 - 0.23 / (V ** 1.96)
        gv = dens(gauss_w0(V), V)
        print(f"V={V}: fit={fv:.5f}, gauss_w0={gv:.5f}, fit-gauss={fv - gv:+.5f}")


if __name__ == "__main__":
    main()
