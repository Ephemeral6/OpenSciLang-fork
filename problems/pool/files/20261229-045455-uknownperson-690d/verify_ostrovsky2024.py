"""Independent pure-stdlib verifier for pool/legacy-077ecedbabeb
(Ostrovsky et al. 2024, Nonlin. Processes Geophys. 31, 219-227).

No local file paths, no third-party dependencies, no bare asserts.
Usage: python verify_ostrovsky2024.py
"""
from fractions import Fraction
import math

G = 0.5
C = 0.09
D = 0.09
L = 0.58


def f_pub(ri, g=G):
    a = 4.0 - 3.0 * g
    return 1.0 - a * ri + math.sqrt(1.0 + (a * ri) ** 2 + (4.0 - 6.0 * g) * ri)


def f_ex(r, g=G, alpha=1.0):
    a = 1.0 + 3.0 * (1.0 - g) * alpha
    b = a * r - 1.0
    return -b + math.sqrt(b * b + 12.0 * (1.0 - g) * alpha * r)


def rhs_eq3(k, p, vz, n2, l_s=L, g=G, c=C, d=D):
    sk = math.sqrt(k)
    ex = n2 * l_s * sk * (1.0 - (3.0 * p / k) * (1.0 - g))
    return vz * vz * l_s * sk - ex - c * (k ** 1.5) / l_s, ex - d * sk * p / l_s


def rk4(rhs, y0, dt, steps):
    k, p = y0
    for _ in range(steps):
        k1 = rhs(k, p)
        k2 = rhs(k + 0.5 * dt * k1[0], p + 0.5 * dt * k1[1])
        k3 = rhs(k + 0.5 * dt * k2[0], p + 0.5 * dt * k2[1])
        k4 = rhs(k + dt * k3[0], p + dt * k3[1])
        k += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        p += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
    return k, p


def main():
    vz = 1.0e-2
    for r in (1.0, 5.0, 10.0, 23.0):
        n2 = r * vz * vz
        kt = (vz * vz * L * L) / (2.0 * C) * f_pub(r)
        pt = (vz * vz * L * L) / D - kt
        et = C * (kt ** 1.5) / L
        kp = (vz * vz * L * L) / (2.0 * C) * f_pub(1.0 / r)
        pp = (vz * vz * L * L) / D - kp
        ep = C * (kp ** 1.5) / L
        res = rhs_eq3(kp, pp, vz, n2)
        sp = vz * vz * L * math.sqrt(kp)
        print(f"[1A] r={r:4.1f}: K_err={(kp/kt-1)*100:+.2f}%, P_err={(pp/pt-1)*100:+.2f}%, eps_err={(ep/et-1)*100:+.2f}%, |res|/shear={abs(res[0])/sp:.4f}")

    for c_v, d_v, r in ((0.09, 0.18, 10.0), (0.09, 0.18, 0.1), (0.05, 0.15, 10.0), (0.18, 0.09, 10.0)):
        k_pub = (vz * vz * L * L) / (2.0 * c_v) * f_pub(r)
        p_pub = (vz * vz * L * L) / d_v - k_pub
        k_ex = (vz * vz * L * L) / (2.0 * c_v) * f_ex(r, G, c_v / d_v)
        p_ex = (vz * vz * L * L - c_v * k_ex) / d_v
        res_pub = rhs_eq3(k_pub, p_pub, vz, r * vz * vz, L, G, c_v, d_v)
        res_ex = rhs_eq3(k_ex, p_ex, vz, r * vz * vz, L, G, c_v, d_v)
        print(f"[1B] C={c_v},D={d_v},r={r}: P_pub={p_pub:+.3e}, P_ex={p_ex:+.3e}, |res_pub|={max(map(abs, res_pub)):.2e}, |res_ex|={max(map(abs, res_ex)):.2e}")

    for r in (1.0, 10.0, 23.0):
        k3 = (vz * vz * L * L) / (2.0 * C) * f_ex(r, G, C / D)
        p3 = (vz * vz * L * L - C * k3) / D
        e3 = C * (k3 ** 1.5) / L
        k2 = (vz * vz * L * L) / (2.0 * G) * f_ex(r, G, G / D)
        p2 = (vz * vz * L * L - G * k2) / D
        e2 = C * (k2 ** 1.5) / L
        print(f"[2A] r={r:4.1f}: K_rel={(k2/k3-1)*100:+.2f}%, P_rel={(p2/p3-1)*100:+.2f}%, eps_rel={(e2/e3-1)*100:+.2f}%")

    # 2A 1D PDE
    def run_pde(cdiss, cons_p, dt=5.0, tend=40000.0):
        ng, z0, z1 = 33, 20.0, 180.0
        dz = (z1 - z0) / (ng - 1)
        zs = [z0 + i * dz for i in range(ng)]
        n2s = [1e-4 * (0.4 + 0.6 * math.exp(-(z - 20.0) / 80.0)) for z in zs]
        ris = [2.0 + 18.0 * ((z - z0) / (z1 - z0)) for z in zs]
        vzs = [math.sqrt(n2 / r) for n2, r in zip(n2s, ris)]
        ks = [1e-6 * math.exp(-0.01 * (z - z0)) for z in zs]
        ps = [1e-6 * math.exp(-0.01 * (z - z0)) for z in zs]
        for _ in range(int(round(tend / dt))):
            kn, pn = list(ks), list(ps)
            for i in range(ng):
                k, p = max(ks[i], 1e-15), max(ps[i], 1e-15)
                sk = math.sqrt(k)
                ex = n2s[i] * L * sk * (1.0 - (3.0 * p / k) * (1.0 - G))
                il, ir = (i - 1 if i > 0 else 1), (i + 1 if i < ng - 1 else ng - 2)
                skr = 0.5 * (sk + math.sqrt(max(ks[ir], 1e-15)))
                skl = 0.5 * (sk + math.sqrt(max(ks[il], 1e-15)))
                dk_d = (5.0 / 3.0) * L * (skr * (ks[ir] - ks[i]) - skl * (ks[i] - ks[il])) / (dz * dz)
                qi, qr, ql = n2s[i] * ps[i], n2s[ir] * ps[ir], n2s[il] * ps[il]
                if cons_p:
                    dp_d = (L / n2s[i]) * (skr * (qr - qi) - skl * (qi - ql)) / (dz * dz)
                else:
                    dp_d = L * ((skr / (0.5 * (n2s[i] + n2s[ir]))) * (qr - qi) - (skl / (0.5 * (n2s[i] + n2s[il]))) * (qi - ql)) / (dz * dz)
                kn[i] = max(ks[i] + dt * (vzs[i] ** 2 * L * sk - ex - cdiss * (k ** 1.5) / L + dk_d), 1e-15)
                pn[i] = max(ps[i] + dt * (ex - D * sk * p / L + dp_d), 1e-15)
            ks, ps = kn, pn
        return zs, ks, ris, vzs

    zs, k_pr, ris, vzs = run_pde(G, False)
    _, k_co, _, _ = run_pde(C, True)
    k_loc = [(v * v * L * L) / (2.0 * C) * f_pub(r) for v, r in zip(vzs, ris)]
    int_idx = [i for i, z in enumerate(zs) if 40.0 <= z <= 160.0]
    print(f"[2A PDE] corr_int_max={max(abs(k_co[i]-k_loc[i])/k_loc[i] for i in int_idx)*100:.2f}%, printed={min(abs(k_pr[i]-k_loc[i])/k_loc[i] for i in range(len(zs)))*100:.2f}%..{max(abs(k_pr[i]-k_loc[i])/k_loc[i] for i in range(len(zs)))*100:.2f}%")

    # 2B non-conservative P diffusion
    ng, dz = 41, 4.0
    n2p = [1e-4 * (0.1 + 0.9 * math.exp(-i * dz / 40.0)) for i in range(ng)]
    wt = [0.5] + [1.0] * (ng - 2) + [0.5]
    zlen = sum(wt) * dz
    a_m = sum(w * n for w, n in zip(wt, n2p)) * dz / zlen
    h_m = zlen / (sum(w / n for w, n in zip(wt, n2p)) * dz)
    sk = math.sqrt(1e-4)
    pe, p2 = [1e-5] * ng, [1e-5] * ng
    m0 = sum(w * n * p for w, n, p in zip(wt, n2p, pe)) * dz
    pi0 = sum(w * p for w, p in zip(wt, p2)) * dz
    for _ in range(4000):
        dt = 200.0
        qe = [n * p for n, p in zip(n2p, pe)]
        q2 = [n * p for n, p in zip(n2p, p2)]
        qen, p2n = list(qe), list(p2)
        for i in range(ng):
            fr = 0.0 if i == ng - 1 else L * sk * (qe[i + 1] - qe[i]) / dz
            fl = 0.0 if i == 0 else L * sk * (qe[i] - qe[i - 1]) / dz
            qen[i] = qe[i] + dt * (fr - fl) / (dz * wt[i])
            fr2 = 0.0 if i == ng - 1 else (L * sk / (0.5 * (n2p[i] + n2p[i + 1]))) * (q2[i + 1] - q2[i]) / dz
            fl2 = 0.0 if i == 0 else (L * sk / (0.5 * (n2p[i] + n2p[i - 1]))) * (q2[i] - q2[i - 1]) / dz
            p2n[i] = p2[i] + dt * (fr2 - fl2) / (dz * wt[i])
        pe = [q / n for q, n in zip(qen, n2p)]
        p2 = p2n
    m_e = sum(w * n * p for w, n, p in zip(wt, n2p, pe)) * dz
    m_2 = sum(w * n * p for w, n, p in zip(wt, n2p, p2)) * dz
    pi_2 = sum(w * p for w, p in zip(wt, p2)) * dz
    print(f"[2B] Eq(A8) drift={abs(m_e-m0)/m0:.2e}, Eq(2) var_loss={(m_2/m0-1)*100:+.2f}%, AM-HM={(h_m/a_m-1)*100:+.2f}%, Eq(2) int(P) drift={abs(pi_2-pi0)/pi0:.2e}")

    # 3A zero-shear attractor
    n2 = 1e-4
    def rhs_a78(k, p, vz_v=0.0):
        sk_v = math.sqrt(k)
        dk = 2.0 * vz_v * vz_v * L * sk_v - n2 * L * sk_v * (1.0 - (3.0 * p / k) * (1.0 + G)) - C * (k ** 1.5) / L
        dp = n2 * L * sk_v * (1.0 - (3.0 * p / k) * (1.0 - G)) - D * sk_v * p / L
        return dk, dp

    disc = (3.0 * C * (1.0 - G) + D) ** 2 + 24.0 * C * D * G
    ustar = (-(3.0 * C * (1.0 - G) + D) + math.sqrt(disc)) / (2.0 * C * D)
    kstar = ustar * n2 * L * L
    pstar = kstar / (D * ustar + 3.0 * (1.0 - G))
    h = 1e-9
    f0, fk, fp = rhs_a78(kstar, pstar), rhs_a78(kstar + h, pstar), rhs_a78(kstar, pstar + h)
    j11, j21 = (fk[0] - f0[0]) / h, (fk[1] - f0[1]) / h
    j12, j22 = (fp[0] - f0[0]) / h, (fp[1] - f0[1]) / h
    tr, det = j11 + j22, j11 * j22 - j12 * j21
    e1, e2 = 0.5 * (tr + math.sqrt(tr * tr - 4.0 * det)), 0.5 * (tr - math.sqrt(tr * tr - 4.0 * det))
    ke, _ = rk4(rhs_a78, (1e-6, 1e-6), 1.0, 40000)
    k3e, _ = rk4(lambda k, p: rhs_eq3(k, p, 0.0, n2), (1e-6, 1e-6), 1.0, 40000)
    print(f"[3A] K*={kstar:.4e}, P*={pstar:.4e}, eigs=({e1:.3e},{e2:.3e}), amp={ke/1e-6:.1f}x, Eq3_decay={k3e:.3e}")

    # 3B dimensions
    d_k = (Fraction(0), Fraction(2), Fraction(-2))
    d_l = (Fraction(0), Fraction(1), Fraction(0))
    d_t = (Fraction(0), Fraction(0), Fraction(1))
    d_diss = tuple(a * Fraction(1, 3) - b for a, b in zip(d_k, d_l))
    print(f"[3B] [D K^(1/3)/L]-[T^-1]={tuple(str(a + b) for a, b in zip(d_diss, d_t))}")

    # 3C Ri=23
    vz23 = math.sqrt(n2 / 23.0)
    k_eq3 = (vz23 * vz23 * L * L) / (2.0 * C) * f_pub(23.0)
    e_eq3 = C * (k_eq3 ** 1.5) / L
    aq, bq = C * D, 3.0 * C * (1.0 - G) + D * (1.0 - 2.0 / 23.0)
    cq = 3.0 * (1.0 - G) * (1.0 - 2.0 / 23.0) - 3.0 * (1.0 + G)
    ua = (-bq + math.sqrt(bq * bq - 4.0 * aq * cq)) / (2.0 * aq)
    ka = ua * n2 * L * L
    ea = C * (ka ** 1.5) / L
    print(f"[3C] Ri=23: K_A78/K_Eq3={ka/k_eq3:.2f}x, eps_A78/eps_Eq3={ea/e_eq3:.2f}x")


if __name__ == "__main__":
    main()
