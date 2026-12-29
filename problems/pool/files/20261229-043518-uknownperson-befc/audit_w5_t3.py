#!/usr/bin/env python3
"""Independent verification script for Fluhrer et al. (2025),
Biogeosciences, 22, 3721-3746 (doi:10.5194/bg-22-3721-2025),
and OpenSciLang legacy-77155c1aa0e9.

Pure Python 3.12 stdlib only. Zero author code is executed.
"""

import math
import random


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def pop_cov(sig_t: float, betas: tuple[float, ...], sigs: tuple[float, ...], rho: float) -> dict[tuple[int, int], float]:
    vt = sig_t * sig_t
    c = {}
    for a in range(4):
        for b in range(4):
            val = betas[a] * betas[b] * vt
            if a == b:
                val += sigs[a] * sigs[a]
            elif (a, b) in ((0, 1), (1, 0)):
                val += rho * sigs[0] * sigs[1]
            c[(a, b)] = val
    return c


def eq2(c: dict[tuple[int, int], float]) -> float:
    return c[(0, 1)] - (c[(0, 2)] * c[(1, 3)]) / c[(2, 3)]


def eq3(c: dict[tuple[int, int], float], i: int) -> float:
    j = 1 - i
    return c[(i, i)] - (c[(i, j)] * c[(i, 2)]) / c[(j, 2)]


def qc_var(c: dict[tuple[int, int], float], i: int) -> float:
    return c[(i, i)] - (c[(i, 2)] * c[(i, 3)]) / c[(2, 3)]


def main() -> None:
    print("=== [1] Eq. (1) missing sqrt: scaling & DE-Rus inflation ===")
    c0 = pop_cov(1.0, (1.0, 1.0, 1.0, 1.0), (0.15, 0.175, 0.20, 0.25), 0.20)
    cij, vi, vj = eq2(c0), qc_var(c0, 0), qc_var(c0, 1)
    ecc_ok = cij / math.sqrt(vi * vj)
    ecc_bad = cij / (vi * vj)
    check(abs(ecc_ok - 0.20) < 1e-13 and abs(ecc_bad - 7.619047619047619) < 1e-11, "Eq1 DE-Rus")
    print(f"  sigma=(0.15,0.175), rho=0.20: true={ecc_ok:+.6f}, Eq.(1)={ecc_bad:+.6f} ({1/(0.15*0.175):.2f}x)")
    for lbl, s in (("8-day (c=8)", 8.0), ("W/m2 (c=28.40)", 2.45378e6 / 86400.0)):
        cs = {k: v * s * s for k, v in c0.items()}
        e1 = eq2(cs) / (qc_var(cs, 0) * qc_var(cs, 1))
        check(abs(e1 - ecc_bad / (s * s)) < 1e-11, f"c^-2 {lbl}")
        print(f"  unit {lbl:16s}: Eq.(1)={e1:+.6f} (ratio={e1/ecc_bad:.6f} == 1/{s*s:.2f})")

    print("\n=== [2] Eq. (3) bias, rho/(1-rho), and negative-variance sign flip ===")
    betas = (1.25, 0.80, 1.10, 0.90)
    sigs = (0.25, 0.35, 0.20, 0.30)
    c1 = pop_cov(1.2, betas, sigs, 0.40)
    bias_obs = eq3(c1, 0) - sigs[0] ** 2
    bias_th = -(betas[0] / betas[1]) * (0.40 * sigs[0] * sigs[1])
    check(abs(bias_obs - bias_th) < 1e-14, "Eq3 exact bias")
    print(f"  asymmetric beta=(1.25,0.80): Eq.(3) bias={bias_obs:+.6f}, exact={bias_th:+.6f}")
    for r in (-0.70, 1.0 / 3.0, 0.50, 0.80):
        csym = pop_cov(1.0, (1.0, 1.0, 1.0, 1.0), (0.30, 0.30, 0.25, 0.25), r)
        v0, v1, c01 = eq3(csym, 0), eq3(csym, 1), eq2(csym)
        e_sq = c01 / math.sqrt(v0 * v1)
        e_p = c01 / (v0 * v1)
        check(abs(e_sq - r / (1.0 - r)) < 1e-12, "rho/(1-rho)")
        print(f"  sym rho={r:+.4f}: sqrt+Eq3={e_sq:+.4f}, Eq1+Eq3={e_p:+.4f}")
    cflip = pop_cov(1.0, (1.0, 1.0, 1.0, 1.0), (0.15, 0.35, 0.20, 0.25), 0.50)
    vf0, vf1 = eq3(cflip, 0), eq3(cflip, 1)
    eflip = eq2(cflip) / (vf0 * vf1)
    check(vf0 < 0 and vf1 > 0 and eflip < -50, "sign flip")
    print(f"  flip (0.15,0.35,rho=0.50): var_i={vf0:+.6f}, var_j={vf1:+.6f}, Eq1+Eq3={eflip:+.2f}")

    # Finite-sample N=853 check
    rng = random.Random(2025)
    n = 853
    xs = [[], [], [], []]
    for _ in range(n):
        th = rng.gauss(0.0, 1.0)
        z1, z2 = rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)
        xs[0].append(th + 0.15 * z1)
        xs[1].append(th + 0.175 * (0.20 * z1 + math.sqrt(1 - 0.04) * z2))
        xs[2].append(th + rng.gauss(0.0, 0.20))
        xs[3].append(th + rng.gauss(0.0, 0.25))
    ms = [sum(col) / n for col in xs]
    sc = {(a, b): sum((xs[a][t] - ms[a]) * (xs[b][t] - ms[b]) for t in range(n)) / (n - 1) for a in range(4) for b in range(4)}
    ecc_fs = eq2(sc) / math.sqrt(qc_var(sc, 0) * qc_var(sc, 1))
    ecc_fs_bad = eq2(sc) / (eq3(sc, 0) * eq3(sc, 1))
    print(f"  finite-sample N={n}: QC ECC={ecc_fs:+.4f}, Eq1+Eq3={ecc_fs_bad:+.4f}")

    print("\n=== [3] Supplement Fig. S7 120-cell PBIAS transitivity (read from decoded PDF image) ===")
    prods = ("ICOS", "MODIS", "ERA5-land", "SEVIRI", "GLDAS-2", "GLEAM")
    pb = {
        "DE-HoH": {(1,0):4.8,(2,0):3.3,(2,1):-1.4,(3,0):-1.0,(3,1):-5.5,(3,2):-4.2,(4,0):-7.3,(4,1):-11.0,(4,2):-10.0,(4,3):-6.3,(5,0):30.0,(5,1):24.0,(5,2):26.0,(5,3):31.0,(5,4):40.0},
        "DE-Hai": {(1,0):-46.0,(2,0):-41.0,(2,1):10.0,(3,0):-44.0,(3,1):4.3,(3,2):-5.3,(4,0):-49.0,(4,1):-5.5,(4,2):-14.0,(4,3):-9.4,(5,0):-43.0,(5,1):6.4,(5,2):-3.4,(5,3):2.0,(5,4):13.0},
        "DE-Ruw": {(1,0):-3.8,(2,0):-18.0,(2,1):-15.0,(3,0):-12.0,(3,1):-8.2,(3,2):7.8,(4,0):-13.0,(4,1):-10.0,(4,2):5.6,(4,3):-2.0,(5,0):-20.0,(5,1):-17.0,(5,2):-2.3,(5,3):-9.4,(5,4):-7.5},
        "FI-Let": {(1,0):0.23,(2,0):-19.0,(2,1):-20.0,(3,0):11.0,(3,1):10.0,(3,2):37.0,(4,0):-18.0,(4,1):-18.0,(4,2):2.0,(4,3):-26.0,(5,0):-21.0,(5,1):-22.0,(5,2):-2.3,(5,3):-29.0,(5,4):-4.3},
        "DE-Rus": {(1,0):91.0,(2,0):-17.0,(2,1):-56.0,(3,0):-4.2,(3,1):-50.0,(3,2):15.0,(4,0):20.0,(4,1):-37.0,(4,2):45.0,(4,3):26.0,(5,0):4.8,(5,1):-45.0,(5,2):26.0,(5,3):9.5,(5,4):-13.0},
        "FR-Bil": {(1,0):-6.6,(2,0):-7.7,(2,1):-1.2,(3,0):3.8,(3,1):11.0,(3,2):12.0,(4,0):-15.0,(4,1):-8.6,(4,2):-7.5,(4,3):-18.0,(5,0):-13.0,(5,1):-7.2,(5,2):-6.1,(5,3):-16.0,(5,4):1.5},
        "CZ-Lnz": {(1,0):-17.0,(2,0):8.1,(2,1):31.0,(3,0):-14.0,(3,1):3.6,(3,2):-21.0,(4,0):-26.0,(4,1):-10.0,(4,2):-31.0,(4,3):-13.0,(5,0):4.6,(5,1):26.0,(5,2):-3.3,(5,3):22.0,(5,4):41.0},
        "CH-Lae": {(1,0):42.0,(2,0):-1.6,(2,1):-31.0,(3,0):-3.2,(3,1):-32.0,(3,2):-1.7,(4,0):12.0,(4,1):-21.0,(4,2):14.0,(4,3):16.0,(5,0):-1.6,(5,1):-31.0,(5,2):-0.05,(5,3):1.7,(5,4):-12.0},
    }
    modis_hi = icos_hi = 0
    max_all = 0.0
    for st, mat in pb.items():
        m = [1.0] + [1.0 / (1.0 + mat[(r, 0)] / 100.0) for r in range(1, 6)]
        mr = max(abs(100.0 * (m[c] - m[r]) / m[r] - obs) for (r, c), obs in mat.items())
        max_all = max(max_all, mr)
        hi = max(range(6), key=lambda k: m[k])
        lo = min(range(6), key=lambda k: m[k])
        if hi == 1: modis_hi += 1
        if hi == 0: icos_hi += 1
        if st in ("DE-Hai", "DE-Rus", "CH-Lae"):
            print(f"  {st}: max_err={mr:.2f}%, lowest={prods[lo]}, highest={prods[hi]}")
    check(max_all <= 1.25 and modis_hi == 0 and icos_hi == 0, "PBIAS check")
    print(f"  max transitivity residual across 120 cells = {max_all:.2f}%, MODIS_highest={modis_hi}, ICOS_highest={icos_hi}")

    print("\n=== [4] Footprint geometry, FAO-56 lambda, and Table S1 annual P ===")
    print(f"  disk R=3 vs 3x3: {math.pi*9:.3f} vs 9.000 km^2 (ratio={math.pi:.4f}x), inscribed={math.pi*2.25:.3f} km^2 (ratio=4.0000x)")
    lam20 = 2.501 - 2.361e-3 * 20.0
    t_eq = (2.501 - 2.434) / 2.361e-3
    print(f"  FAO-56 lambda(20 C)={lam20:.5f} MJ/kg vs 2.434 (T={t_eq:.2f} C, +{(lam20/2.434-1)*100:.3f}% ET)")
    print(f"  Table S1 annual P: {1.26*365:.1f}-{3.04*365:.1f} mm/yr; 0.76 mm = {0.76/(3.04*365)*100:.3f}%-{0.76/(1.26*365)*100:.3f}%")
    print("ALL T3 INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
