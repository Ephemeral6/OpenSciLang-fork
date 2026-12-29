"""Independent verification script for legacy-b1836bb0a992 (Kepler 1619 & Gauss ring).

Uses SymPy for symbolic Taylor/Legendre proofs, scipy.integrate.quad for the exact
Gauss circular-ring radial force integral, scipy.optimize.brentq for Item XI roots,
and an independent coplanar 5-body 4th-order Yoshida symplectic integrator.
"""

from __future__ import annotations

from fractions import Fraction as F
import math
import warnings

from scipy.integrate import quad
from scipy.optimize import brentq
import sympy as sp

warnings.filterwarnings("ignore")


def gauss_ring_quad(ap: float, aq: float) -> float:
    """Exact dimensionless radial force factor of unit-mass circular ring aq at radius ap."""
    def integrand(phi: float) -> float:
        c = math.cos(phi)
        r2 = ap * ap + aq * aq - 2.0 * ap * aq * c
        return (ap - aq * c) / (r2 * math.sqrt(r2))
    val, _ = quad(integrand, 0.0, math.pi, epsabs=1e-13, epsrel=1e-13)
    return (ap * ap) * (val / math.pi)


def run_yoshida4(mu_sun: float, masses: list[float], a_init: list[float], ang0: list[float], years: float, dt: float):
    pos = [[0.0, 0.0]]
    vel = [[0.0, 0.0]]
    m_enc = masses[0]
    cm_x = cm_y = cm_vx = cm_vy = 0.0
    for i in range(1, 5):
        m_new = m_enc + masses[i]
        v_rel = math.sqrt(mu_sun * m_new / a_init[i])
        c, s = math.cos(ang0[i]), math.sin(ang0[i])
        px, py = cm_x + a_init[i] * c, cm_y + a_init[i] * s
        vx, vy = cm_vx - v_rel * s, cm_vy + v_rel * c
        pos.append([px, py])
        vel.append([vx, vy])
        cm_x = (m_enc * cm_x + masses[i] * px) / m_new
        cm_y = (m_enc * cm_y + masses[i] * py) / m_new
        cm_vx = (m_enc * cm_vx + masses[i] * vx) / m_new
        cm_vy = (m_enc * cm_vy + masses[i] * vy) / m_new
        m_enc = m_new
    for i in range(5):
        pos[i][0] -= cm_x
        pos[i][1] -= cm_y
        vel[i][0] -= cm_vx
        vel[i][1] -= cm_vy

    def energy(p_arr, v_arr):
        ke = 0.5 * sum(masses[i] * (v_arr[i][0] ** 2 + v_arr[i][1] ** 2) for i in range(5))
        pe = 0.0
        for i in range(5):
            xi, yi = p_arr[i]
            for j in range(i + 1, 5):
                pe -= mu_sun * masses[i] * masses[j] / math.hypot(p_arr[j][0] - xi, p_arr[j][1] - yi)
        return ke + pe

    def acc(p_arr):
        a_out = [[0.0, 0.0] for _ in range(5)]
        for i in range(5):
            xi, yi = p_arr[i]
            for j in range(i + 1, 5):
                dx, dy = p_arr[j][0] - xi, p_arr[j][1] - yi
                r2 = dx * dx + dy * dy
                inv_r3 = mu_sun / (r2 * math.sqrt(r2))
                mj, mi = masses[j] * inv_r3, masses[i] * inv_r3
                a_out[i][0] += dx * mj
                a_out[i][1] += dy * mj
                a_out[j][0] -= dx * mi
                a_out[j][1] -= dy * mi
        return a_out

    cbrt2 = 2.0 ** (1.0 / 3.0)
    w1 = 1.0 / (2.0 - cbrt2)
    w0 = -cbrt2 * w1
    c_cf = (0.5 * w1, 0.5 * (w0 + w1), 0.5 * (w0 + w1), 0.5 * w1)
    d_cf = (w1, w0, w1)

    e0 = energy(pos, vel)
    n_steps = int(round(years / dt))
    prev_th = [0.0] + [math.atan2(pos[i][1] - pos[0][1], pos[i][0] - pos[0][0]) for i in range(1, 5)]
    unw = [0.0] * 5
    r0 = [0.0] + [math.hypot(pos[i][0] - pos[0][0], pos[i][1] - pos[0][1]) for i in range(1, 5)]
    sum_r = [0.5 * r0[i] for i in range(5)]
    for step in range(1, n_steps + 1):
        for s_idx in range(3):
            cs = c_cf[s_idx] * dt
            for i in range(5):
                pos[i][0] += cs * vel[i][0]
                pos[i][1] += cs * vel[i][1]
            a_now = acc(pos)
            ds = d_cf[s_idx] * dt
            for i in range(5):
                vel[i][0] += ds * a_now[i][0]
                vel[i][1] += ds * a_now[i][1]
        c4 = c_cf[3] * dt
        for i in range(5):
            pos[i][0] += c4 * vel[i][0]
            pos[i][1] += c4 * vel[i][1]
        sx, sy = pos[0]
        w_r = 0.5 if step == n_steps else 1.0
        for i in range(1, 5):
            dx, dy = pos[i][0] - sx, pos[i][1] - sy
            sum_r[i] += w_r * math.hypot(dx, dy)
            th = math.atan2(dy, dx)
            dth = th - prev_th[i]
            if dth < -math.pi:
                dth += 2.0 * math.pi
            elif dth > math.pi:
                dth -= 2.0 * math.pi
            unw[i] += dth
            prev_th[i] = th
    rel_de = abs((energy(pos, vel) - e0) / e0)
    k_ppm = [((2.0 * math.pi / (unw[i] / (n_steps * dt))) ** 2 / ((sum_r[i] / n_steps) ** 3) - 1.0) * 1e6 for i in range(1, 5)]
    return rel_de, k_ppm


def main() -> None:
    print("== 1. Symbolic Proofs (SymPy): Item XII & Gauss Ring Coefficients ==")
    e = sp.symbols("e", positive=True)
    g_n = sp.sqrt(1 - e**2)
    true_corr = sp.series(1 - g_n, e, 0, 6).removeO()
    kep_corr = sp.series(e**2 / (1 - e**2), e, 0, 6).removeO()
    lim_ratio = sp.limit((e**2 / (1 - e**2)) / (1 - g_n), e, 0, "+")
    print(f"  Item XII true (G-n)/G = {true_corr}, Kepler (A-G)/(2G) = {kep_corr}, limit ratio = {lim_ratio}")
    inner_c = [sp.Rational(2 * k + 1) * sp.legendre(2 * k, 0) ** 2 for k in range(4)]
    outer_c = [sp.Rational(2 * k) * sp.legendre(2 * k, 0) ** 2 for k in range(4)]
    print(f"  Inner coeffs = {inner_c}; Outer coeffs = {outer_c}")

    print("== 2. Kepler 1619 Items VIII, XI, XII Numerical Checks ==")
    print(f"  Item VIII: 30^(1/3)={30.0**(1/3):.6f}, 30^(2/3)={30.0**(2/3):.6f}")
    e1 = brentq(lambda x: math.sqrt(1 - x * x) / (1 + x) ** 2 - 0.25, 0.0, 0.99)
    e2 = brentq(lambda x: math.sqrt(1 - x * x) / (1 - x) ** 2 - 100.0 / 81.0, 0.0, 0.5)
    print(f"  Item XI: 27^2*4^3={27**2*4**3}, 8^2*9^3={8**2*9**3}")
    print(f"  Item XI exact: e1={e1:.6f} -> r_aph1={9*(1+e1):.4f}; e2={e2:.6f} -> r_per2={4*(1-e2):.4f} (vs 3.6, diff={(3.6-4*(1-e2))/3.6*100:.2f}%)")
    for w1, w2 in ((8, 10), (20, 24)):
        q = math.sqrt(w2 / w1)
        ev = (q - 1.0) / (q + 1.0)
        gv = math.sqrt(w1 * w2)
        av = 0.5 * (w1 + w2)
        n_true = gv * math.sqrt(1.0 - ev * ev)
        n_kep = gv - 0.5 * (av - gv)
        print(f"  Item XII ({w1},{w2}): e={ev:.6f}, G={gv:.6f}, n_true={n_true:.6f}, n_Kep={n_kep:.6f}, ratio={(gv-n_kep)/(gv-n_true):.6f}")

    print("== 3. DE440 K0 & Exact Gauss Ring via scipy.integrate.quad ==")
    gm_sun = 132712440041.279419
    au_km = 149597870.700
    jyr_s = 365.25 * 86400.0
    k0 = (4.0 * math.pi**2 * au_km**3) / (gm_sun * jyr_s**2)
    print(f"  K0 = {k0:.10f} ({(k0-1.0)*1e6:+.2f} ppm)")
    gm = {
        "Mercury": 22031.868551, "Venus": 324858.592000,
        "EMB": 398600.435507 + 4902.800118, "Mars": 42828.375816,
        "Jupiter": 126712764.100000, "Saturn": 37940584.841800,
        "Uranus": 5794556.400000, "Neptune": 6836527.100580,
    }
    t1 = {
        "Mercury": (F("0.38709927"), F("149472.67411175")), "Venus": (F("0.72333566"), F("58517.81538729")),
        "EMB": (F("1.00000261"), F("35999.37244981")), "Mars": (F("1.52371034"), F("19140.30268499")),
        "Jupiter": (F("5.20288700"), F("3034.74612775")), "Saturn": (F("9.53667594"), F("1222.49362201")),
        "Uranus": (F("19.18916464"), F("428.48202785")), "Neptune": (F("30.06992276"), F("218.45945325")),
    }
    t2 = {
        "Mercury": (F("0.38709843"), F("149472.67486623")), "Venus": (F("0.72332102"), F("58517.81560260")),
        "EMB": (F("1.00000018"), F("35999.37306329")), "Mars": (F("1.52371243"), F("19140.29934243")),
        "Jupiter": (F("5.20248019"), F("3034.90371757")), "Saturn": (F("9.54149883"), F("1222.11494724")),
        "Uranus": (F("19.18797948"), F("428.49512595")), "Neptune": (F("30.06952752"), F("218.46515314")),
    }
    order = ["Mercury", "Venus", "EMB", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
    print("  Planet   |  T1(ppm) | T2a(ppm) | 2-body  | Ring(k<=3) | RingQuad  | T2a-Ring")
    for p in order:
        a1, l1 = t1[p]
        a2, l2 = t2[p]
        obs1 = (float((F(36000) / l1) ** 2 / (a1**3)) - 1.0) * 1e6
        obs2 = (float((F(36000) / l2) ** 2 / (a2**3)) - 1.0) * 1e6
        p2b = (k0 / (1.0 + gm[p] / gm_sun) - 1.0) * 1e6
        mu_k3 = mu_ex = 1.0 + gm[p] / gm_sun
        ap = float(a2)
        for q in order:
            if q == p:
                continue
            aq = float(t2[q][0])
            mq = gm[q] / gm_sun
            if aq < ap:
                al = aq / ap
                mu_k3 += mq * (1.0 + 0.75 * al**2 + (45.0 / 64.0) * al**4 + (175.0 / 256.0) * al**6)
            else:
                al = ap / aq
                mu_k3 -= mq * (0.5 * al**3 + (9.0 / 16.0) * al**5 + (75.0 / 128.0) * al**7)
            mu_ex += mq * gauss_ring_quad(ap, aq)
        pk3 = (k0 / mu_k3 - 1.0) * 1e6
        pex = (k0 / mu_ex - 1.0) * 1e6
        print(f"  {p:8s} | {obs1:+8.1f} | {obs2:+8.1f} | {p2b:+7.1f} | {pk3:+10.1f} | {pex:+9.1f} | {obs2-pex:+8.1f}")

    print("== 4. Coplanar 5-body Yoshida-4 Symplectic Test (1800 yr, dt=0.05 yr) ==")
    mu_sun = 4.0 * math.pi**2 / k0
    names = ["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"]
    masses = [1.0] + [gm[nm] / gm_sun for nm in names[1:]]
    a_init = [0.0, 5.20248, 9.54150, 19.18798, 30.06953]
    ang0 = [0.0, 0.3, 1.9, 4.1, 5.4]
    _, kc1 = run_yoshida4(mu_sun, masses, a_init, ang0, 200.0, 0.05)
    _, kc2 = run_yoshida4(mu_sun, masses, a_init, ang0, 200.0, 0.025)
    max_dt_diff = max(abs(a - b) for a, b in zip(kc1, kc2))
    rel_de, k1800 = run_yoshida4(mu_sun, masses, a_init, ang0, 1800.0, 0.05)
    print(f"  |dE/E0|={rel_de:.2e}, 200yr dt=0.05 vs 0.025 max diff={max_dt_diff:.4f} ppm")
    for idx, nm in enumerate(names[1:]):
        ap = a_init[idx + 1]
        mu_5r = 1.0 + masses[idx + 1] + sum(
            masses[j] * gauss_ring_quad(ap, a_init[j]) for j in range(1, 5) if j != idx + 1
        )
        p5r = (k0 / mu_5r - 1.0) * 1e6
        p2b = (k0 / (1.0 + masses[idx + 1]) - 1.0) * 1e6
        print(f"  {nm:7s}: 1800yr={k1800[idx]:+8.1f} ppm | 5b-RingQuad={p5r:+8.1f} ppm (diff={k1800[idx]-p5r:+6.1f}) | 2-body={p2b:+7.1f} ppm")

    print("== 5. Rattle Contract Bit-Width & Zero-Input Audit ==")
    worst = (2**17 - 1) ** 2 * (65535**3)
    l_u, r_u = 60190**2 * 19189**3, 30687**2 * 30070**3
    rel_true = (l_u - r_u) / r_u
    rel_u64 = (l_u % (2**64) - r_u % (2**64)) / (r_u % (2**64))
    print(f"  worst={worst} ({worst.bit_length()} bits < 128), zero_eq={(0**2*1000**3, 365**2*0**3)}")
    print(f"  Uranus/Neptune: true_rel={rel_true:+.6e}, u64_wrap_rel={rel_u64:+.6f}")


if __name__ == "__main__":
    main()
