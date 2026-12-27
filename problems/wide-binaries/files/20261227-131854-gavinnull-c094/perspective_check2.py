"""Second part of the independent check (reuses perspective_check.py):
(1) Bensby, Feltzing & Oey 2014 (arXiv:1309.2631v2, Appendix A, table tab:dispersions) velocity models,
    heliocentric = LSR-frame Gaussian minus solar motion (11.10, 12.24, 7.25) km/s (Schoenrich+2010),
    galactic -> ICRS with the Hipparcos rotation matrix (ESA 1997, Vol. 1, Sec. 1.5.3);
(2) the scaling constant k = ratio * d * sqrt(M) / (s/10 kau)^1.5;
(3) subtraction of the first-order term theta*Vr_hat*e with different Vr estimates (s=30 kau, d=50 pc);
(4) El-Badry 2019 comparison: per-component (RA, Dec) differences, sigma_1D = 25 km/s.
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from perspective_check import (PC_AU, vc_kms, unit, geometry, dv_all, radec_basis, skyv, rotate)

SEED = 20261230
N = 200_000
A_G = np.array([[-0.0548755604, +0.4941094279, -0.8676661490],
                [-0.8734370902, -0.4448296300, -0.1980763734],
                [-0.4838350155, +0.7469822445, +0.4559837762]])
# Hipparcos convention: r_icrs = A_G r_gal (checked below via the north galactic pole).
SUN = np.array([11.10, 12.24, 7.25])
COMP = {"thin": ((35, 20, 16), -15, 0.85), "thick": ((67, 38, 35), -46, 0.09),
        "halo": ((160, 90, 90), -220, 0.0015)}


def sample_bensby(rng, n, mix):
    names = list(COMP) if mix else ["thin"]
    w = np.array([COMP[c][2] for c in names]); w = w / w.sum()
    idx = rng.choice(len(names), size=n, p=w)
    V = np.empty((n, 3))
    for j, c in enumerate(names):
        sel = idx == j
        sig, vasym, _ = COMP[c]
        V[sel] = rng.normal(size=(sel.sum(), 3)) * sig + np.array([0, vasym, 0])
    Vhel_gal = V - SUN
    return Vhel_gal @ A_G.T  # each row: A_G @ v_gal -> ICRS


def kvals(rng, Vsampler, s=10.0, d=100.0, M=1.0):
    th = np.full(N, s * 1e3 / (d * PC_AU))
    n1, n2, _ = geometry(rng, N, th)
    V = Vsampler(rng, N)
    vc = vc_kms(M, s)
    f = d * np.sqrt(M) / (s / 10) ** 1.5
    return [tuple(np.percentile(x / vc, [50, 90]) * f) for x in dv_all(V, n1, n2)]


def main():
    rng = np.random.default_rng(SEED)
    # sanity of the rotation matrix: galactic north pole -> (RA, Dec) = (192.85948, 27.12825)
    ngp = A_G @ np.array([0, 0, 1.0])
    print("NGP RA,Dec:", np.degrees(np.arctan2(ngp[1], ngp[0])) % 360, np.degrees(np.arcsin(ngp[2])))
    models = {"a_iso40": lambda r, n: 40.0 * unit(r.normal(size=(n, 3))),
              "b_thin": lambda r, n: sample_bensby(r, n, False),
              "b_mix": lambda r, n: sample_bensby(r, n, True),
              "elbadry_sig25": lambda r, n: 25.0 * r.normal(size=(n, 3))}
    print("k values (s=10 kau, d=100 pc, M=1): A med/p90 | PT med/p90 | RD med/p90")
    for name, f in models.items():
        ks = kvals(rng, f)
        print(f"  {name:14s}" + " | ".join(f"{m:.3f} {p:.3f}" for m, p in ks))
    for name in ("b_mix",):
        ks = kvals(rng, models[name], s=20.0, d=100.0, M=1.0)
        print(f"  {name} at s=20 kau d=100 pc M=1 raw ratio medians: "
              + " ".join(f"{m * (2 ** 1.5) / 100:.4f}" for m, _ in ks))
    # (3) subtraction test, b_mix, s=30 kau, d=50 pc
    n = 100_000
    th = np.full(n, 30e3 / (50 * PC_AU))
    n1, n2, t = geometry(rng, n, th)
    V = sample_bensby(rng, n, True)
    nm = unit(n1 + n2)
    k = unit(np.cross(n2, n1))
    ang = np.arctan2(np.linalg.norm(np.cross(n2, n1), axis=-1), np.sum(n1 * n2, -1))
    delta = skyv(V, n1) - rotate(skyv(V, n2), k, ang)  # in tangent plane of star 1
    e1 = unit(n2 - np.sum(n2 * n1, -1, keepdims=True) * n1)  # separation direction at star 1
    Vmean = sample_bensby(np.random.default_rng(1), 2_000_000, True).mean(0)
    est = {"exact Vr(mid)": np.sum(V * nm, -1),
           "RV of star 1": np.sum(V * n1, -1),
           "RV star 1 + 1 km/s noise": np.sum(V * n1, -1) + rng.normal(size=n),
           "none (Vr=0)": np.zeros(n),
           "population mean V": np.sum(Vmean * nm, -1)}
    print("subtraction test (b_mix, 30 kau, 50 pc): residual median / p90 km/s")
    for name, vr in est.items():
        r = np.linalg.norm(delta - th[:, None] * vr[:, None] * e1, axis=-1)
        print(f"  {name:26s} {np.median(r):.5f} {np.percentile(r, 90):.5f}")
    # (4) El-Badry comparison: per-component 1D |dV| medians (RA and Dec pooled)
    print("El-Badry-style per-component |dV| median, sigma_1D=25 km/s (km/s):")
    for d in (34.4, 100.0):
        out = []
        for s_pc in (0.1, 1.0, 10.0):
            th = np.full(n, s_pc / d)
            n1, n2, _ = geometry(rng, n, th)
            V = 25.0 * rng.normal(size=(n, 3))
            v1, v2 = skyv(V, n1), skyv(V, n2)
            ea1, ed1 = radec_basis(n1); ea2, ed2 = radec_basis(n2)
            da = np.sum(v1 * ea1, -1) - np.sum(v2 * ea2, -1)
            dd = np.sum(v1 * ed1, -1) - np.sum(v2 * ed2, -1)
            out.append(np.median(np.abs(np.concatenate([da, dd]))))
        print(f"  d={d:5.1f} pc: s=0.1,1,10 pc -> " + " ".join(f"{x:.3f}" for x in out))


if __name__ == "__main__":
    main()
