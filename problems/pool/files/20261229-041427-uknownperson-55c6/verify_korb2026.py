"""Independent pure-stdlib verification script for legacy-d0ecd12e6c00 (Korb et al. 2026, WES 11, 2567-2583).

No author C++/CUDA/Python code is executed. Pure Python standard library (fractions, math).
"""

from fractions import Fraction as F
import math

W1D = {-1: F(1, 6), 0: F(2, 3), 1: F(1, 6)}
DIRS = [(i, k, l) for i in (-1, 0, 1) for k in (-1, 0, 1) for l in (-1, 0, 1)]
W3D = {d: W1D[d[0]] * W1D[d[1]] * W1D[d[2]] for d in DIRS}


def fwd1(fm, f0, fp, v):
    m0 = fm + f0 + fp
    m1 = fp - fm - v * m0
    m2 = (fp + fm) - 2 * v * (fp - fm) + v * v * m0
    return m0, m1, m2


def bwd1(m0, m1, m2, v):
    v2 = v * v
    return (
        (m2 + m0 * (v2 - v)) * F(1, 2) + m1 * (v - F(1, 2)),
        (m0 - m2) - m0 * v2 - 2 * m1 * v,
        (m2 + m0 * (v2 + v)) * F(1, 2) + m1 * (v + F(1, 2)),
    )


def fwd3(g, u):
    ux, uy, uz = u
    tz = {}
    for i in (-1, 0, 1):
        for k in (-1, 0, 1):
            c0, c1, c2 = fwd1(g[(i, k, -1)], g[(i, k, 0)], g[(i, k, 1)], uz)
            tz[(i, k, 0)], tz[(i, k, 1)], tz[(i, k, 2)] = c0, c1, c2
    ty = {}
    for i in (-1, 0, 1):
        for c in (0, 1, 2):
            b0, b1, b2 = fwd1(tz[(i, -1, c)], tz[(i, 0, c)], tz[(i, 1, c)], uy)
            ty[(i, 0, c)], ty[(i, 1, c)], ty[(i, 2, c)] = b0, b1, b2
    km = {}
    for b in (0, 1, 2):
        for c in (0, 1, 2):
            a0, a1, a2 = fwd1(ty[(-1, b, c)], ty[(0, b, c)], ty[(1, b, c)], ux)
            km[(0, b, c)], km[(1, b, c)], km[(2, b, c)] = a0, a1, a2
    return km


def bwd3(km, u):
    ux, uy, uz = u
    tx = {}
    for b in (0, 1, 2):
        for c in (0, 1, 2):
            tx[(-1, b, c)], tx[(0, b, c)], tx[(1, b, c)] = bwd1(km[(0, b, c)], km[(1, b, c)], km[(2, b, c)], ux)
    ty = {}
    for i in (-1, 0, 1):
        for c in (0, 1, 2):
            ty[(i, -1, c)], ty[(i, 0, c)], ty[(i, 1, c)] = bwd1(tx[(i, 0, c)], tx[(i, 1, c)], tx[(i, 2, c)], uy)
    g = {}
    for i in (-1, 0, 1):
        for k in (-1, 0, 1):
            g[(i, k, -1)], g[(i, k, 0)], g[(i, k, 1)] = bwd1(ty[(i, k, 0)], ty[(i, k, 1)], ty[(i, k, 2)], uz)
    return g


def main():
    print("== [1] D3Q27 F16 even-moment double-shift & negative populations ==")
    theta = F(1)
    g_rest = {d: W3D[d] * theta for d in DIRS}
    for mode in ("vf_code", "paper_literal", "paper_zero_eq"):
        km = {(a, b, c): F(0) for a in (0, 1, 2) for b in (0, 1, 2) for c in (0, 1, 2)}
        km[(0, 0, 0)] = theta
        if mode == "vf_code":
            k2, k4, k6 = F(1, 3), F(1, 9), F(1, 27)
        elif mode == "paper_literal":
            k2, k4, k6 = F(2, 3), F(4, 9), F(2, 27)
        else:
            k2, k4, k6 = F(1, 3), F(1, 3), F(1, 27)
        for idx in ((2, 0, 0), (0, 2, 0), (0, 0, 2)):
            km[idx] = k2 * theta
        for idx in ((2, 2, 0), (2, 0, 2), (0, 2, 2)):
            km[idx] = k4 * theta
        km[(2, 2, 2)] = k6 * theta
        gp = bwd3(km, (F(0), F(0), F(0)))
        m0 = sum(gp.values())
        m1x = sum(d[0] * gp[d] for d in DIRS)
        print(f"  {mode:13s}: m0={m0} m1x={m1x} g000={gp[(0,0,0)]} g100={gp[(1,0,0)]} g110={gp[(1,1,0)]} g111={gp[(1,1,1)]}")

    u_flow = (F(5, 100), F(-3, 100), F(2, 100))
    km_fl = {(a, b, c): F(0) for a in (0, 1, 2) for b in (0, 1, 2) for c in (0, 1, 2)}
    km_fl[(0, 0, 0)] = theta
    for idx in ((2, 0, 0), (0, 2, 0), (0, 0, 2)):
        km_fl[idx] = F(2, 3) * theta
    for idx in ((2, 2, 0), (2, 0, 2), (0, 2, 2)):
        km_fl[idx] = F(4, 9) * theta
    km_fl[(2, 2, 2)] = F(2, 27) * theta
    min_lit = min(bwd3(km_fl, u_flow).values())
    for idx in ((2, 0, 0), (0, 2, 0), (0, 0, 2)):
        km_fl[idx] = F(1, 3) * theta
    for idx in ((2, 2, 0), (2, 0, 2), (0, 2, 2)):
        km_fl[idx] = F(1, 9) * theta
    km_fl[(2, 2, 2)] = F(1, 27) * theta
    min_vf = min(bwd3(km_fl, u_flow).values())
    print(f"  flowing u=(0.05,-0.03,0.02): min(g*) paper_literal={float(min_lit):+.6f} vs vf_code={float(min_vf):+.6f}")

    print("\n== [2] Appendix B iMEM Eq. (B8) lattice sum & 1/c error ==")
    s_i2 = sum(W3D[d] * d[0] ** 2 for d in DIRS if d[2] == -1)
    s_k2 = sum(W3D[d] * d[1] ** 2 for d in DIRS if d[2] == -1)
    s_l2 = sum(W3D[d] * d[2] ** 2 for d in DIRS if d[2] == -1)
    print(f"  bottom-wall sums: i^2={s_i2}, k^2={s_k2}, l^2={s_l2}")
    for name, G in [("CNBL", 5.0), ("GABLS1", 8.0)]:
        c = math.sqrt(3.0) * G / 0.1
        print(f"  {name} (G={G} m/s, Ma=0.1): missing dt/dx factor c={c:.2f}x")

    print("\n== [3] Appendix C 3D Gaussian hill & Pe=10^5 supersonic check ==")
    peak_c2 = 1.0 / 1.6
    peak_3d = (1.0 / 1.6) ** 1.5
    print(f"  Pe=1 T_end=0.3*s0/U: Eq.(C2) 2D peak={peak_c2:.6f} vs exact 3D={peak_3d:.6f} ({100*(peak_c2-peak_3d)/peak_3d:+.2f}%, mass x{math.sqrt(1.6):.4f})")
    for pe in (1e5, 1e4):
        mas = [3.0 * (pe * 1e-5 / N) for N in (2, 4, 8, 16)]
        print(f"  Pe={pe:.0e} Ma_3D(N=2,4,8,16)={[round(x, 5) for x in mas]}")

    print("\n== [4] Table D1 vs Zenodo 20512678 scaling files ==")
    weak = [(1, 181231), (2, 203006), (4, 212298), (8, 212259)]
    strong = [(1, 181231), (2, 108844), (4, 63200), (8, 61401)]
    sref = [(1, 181231), (2, 91198), (4, 44491), (8, 22666)]
    t_s = [1.81, 1.09, 0.63, 0.55]
    t_r = [1.81, 0.92, 0.45, 0.23]
    for (p, ms), pr in zip(strong, t_s):
        v = ms / 1e5
        print(f"  strong {p} GPU: arch={v:.5f} printed={pr:.2f} diff={pr-v:+.5f} ({(pr-v)/0.005:+.2f} half-ULPs)")
    for (p, ms), pr in zip(sref, t_r):
        v = ms / 1e5
        print(f"  sref   {p} GPU: arch={v:.5f} printed={pr:.2f} diff={pr-v:+.5f} ({(pr-v)/0.005:+.2f} half-ULPs)")
    print(f"  8-GPU eff: archived={100*22666/61401:.2f}% vs Table D1={100*0.23/0.55:.2f}% (interval [{100*0.225/0.555:.2f}%, {100*0.235/0.545:.2f}%])")
    print(f"  weak area ratios (3060x3600): {[round(a/(3060*3600),2) for a in (7200*3600, 7200*7200, 14400*7200)]}")

    print("\n== [5] GABLS1 plane.csv node 0/1/2 buoyancy flux & u_* ==")
    # From archived plane.csv: (z, wtheta, u'w', v'w')
    g, th_r = 9.81, 263.5
    for idx, (z, wt, uw, vw) in enumerate([
        (1.0, -1.089011316071264446e-02, -6.100888550281524658e-02, -3.776418929919600487e-02),
        (3.0, -1.080816099420189857e-02, -6.076208874583244324e-02, -3.586888872087001801e-02),
        (5.0, -1.066772325430065393e-02, -6.028774660080671310e-02, -3.423251444473862648e-02),
    ]):
        us = math.sqrt(math.hypot(uw, vw))
        bf = -g * wt / th_r * 1e4
        print(f"  node {idx} (z={z:.0f} m): u_*={us:.5f}  buoy_flux*1e4={bf:.5f}")
    print("DONE.")


if __name__ == "__main__":
    main()
