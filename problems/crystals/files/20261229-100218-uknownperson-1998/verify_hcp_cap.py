"""Independent Ewald verification of crystals/20261226-162313-ephemeral6-696b.
Does not import or execute any author-supplied code.
Uses independent splitting parameters alpha = 0.20 and 0.25 (vs author's 0.125).
No local paths or external data required.
"""
import math
import mpmath as mp


def build_real_groups(R_max: float = 13.0, xmin: float = 0.55):
    groups = {}
    kmax = int(math.ceil(R_max / math.sqrt(xmin))) + 1
    for k in range(-kmax, kmax + 1):
        q = k * k
        if q * xmin > R_max * R_max:
            continue
        e = abs(k) % 2
        rem = R_max * R_max - q * xmin
        imax = int(math.ceil(math.sqrt(max(0.0, rem) * 4.0 / 3.0))) + 2
        for i in range(-imax, imax + 1):
            u = 3 * i + e
            for j in range(-imax, imax + 1):
                v = 3 * j + e
                if k == 0 and i == 0 and j == 0:
                    continue
                p = u * u + u * v + v * v
                if p / 9.0 + q * xmin <= R_max * R_max:
                    groups[(p, q)] = groups.get((p, q), 0) + 1
    return sorted((p, q, mult) for (p, q), mult in groups.items())


def build_recip_groups(G2_max: float = 150.0):
    rg = []
    Nmax = int(G2_max / (16 * math.pi ** 2 / 3)) + 2
    for h in range(-Nmax, Nmax + 1):
        for k in range(-Nmax, Nmax + 1):
            N = h * h - h * k + k * k
            gpar = (16 * math.pi ** 2 / 3) * N
            if gpar > G2_max:
                continue
            for l in range(-10, 11):
                if N == 0 and l == 0:
                    continue
                if gpar + math.pi ** 2 * l * l / 0.75 > G2_max:
                    continue
                w = 1.0 + math.cos(2 * math.pi * (h + k) / 3.0 + math.pi * l)
                if w > 1e-12:
                    rg.append((N, l, w))
    return rg


def ewald_Sm(x, m: int, alpha, groups, rg):
    S = Sp = Spp = mp.mpf(0)
    for p, q, mult in groups:
        s = mp.mpf(p) / 9 + q * x
        as_ = alpha * s
        em = mp.exp(-as_)
        t = term = mp.mpf(1)
        Ts = [t]
        for j in range(1, m + 2):
            term = term * as_ / j
            t = t + term
            Ts.append(t)
        inv_sm = s ** (-m)
        S += mult * em * Ts[m - 1] * inv_sm
        if q:
            Sp += mult * (-m * q) * em * Ts[m] * (inv_sm / s)
            Spp += mult * (m * (m + 1) * q * q) * em * Ts[m + 1] * (inv_sm / (s * s))
    S -= alpha ** m / mp.factorial(m)
    pref0 = 2 * mp.pi ** mp.mpf("1.5") * alpha ** (m - mp.mpf("1.5")) / (
        (m - mp.mpf("1.5")) * mp.factorial(m - 1) * mp.sqrt(3)
    )
    S += pref0 * x ** mp.mpf("-0.5")
    Sp += pref0 * mp.mpf("-0.5") * x ** mp.mpf("-1.5")
    Spp += pref0 * mp.mpf("0.75") * x ** mp.mpf("-2.5")
    gpref = mp.pi ** mp.mpf("1.5") / (mp.factorial(m - 1) * mp.sqrt(3 * x))
    for N, l, w in rg:
        C = ((16 * mp.pi ** 2 / 3) * N + (mp.pi ** 2 * l * l) / x) / 4
        z = C / alpha
        if z < 80:
            S += gpref * w * C ** (m - mp.mpf("1.5")) * mp.gammainc(mp.mpf("1.5") - m, z)
    return S, Sp, Spp


def eval_P(x, alpha, groups, rg):
    A, Ap, App = ewald_Sm(x, 3, alpha, groups, rg)
    B, Bp, Bpp = ewald_Sm(x, 6, alpha, groups, rg)
    P = -A * A / (2 * B)
    Pp = -A * Ap / B + (A * A * Bp) / (2 * B * B)
    Ppp = -(Ap * Ap + A * App) / B + 2 * A * Ap * Bp / (B * B) + A * A * Bpp / (2 * B * B) - A * A * Bp * Bp / (B * B * B)
    return P, Pp, Ppp


def main() -> None:
    mp.mp.dps = 40
    groups = build_real_groups(13.0)
    rg = build_recip_groups(150.0)
    # Ideal HCP NN check
    nn = sum(m for p, q, m in groups if p / 9.0 + q * (2.0 / 3.0) < 1.01)
    assert nn == 12
    x23 = mp.mpf(2) / 3
    P20, _, _ = eval_P(x23, mp.mpf("0.20"), groups, rg)
    P25, _, _ = eval_P(x23, mp.mpf("0.25"), groups, rg)
    assert abs(P20 - P25) < mp.mpf("1e-16")
    print(f"[PASS] alpha invariance at x=2/3: |P(0.20)-P(0.25)|={mp.nstr(abs(P20-P25), 4)}")

    alp = mp.mpf("0.20")
    xstar = mp.mpf("0.66647900248777723")
    _, Pp0, Ppp0 = eval_P(xstar, alp, groups, rg)
    xstar = xstar - Pp0 / Ppp0
    Ps, _, Ppps = eval_P(xstar, alp, groups, rg)
    xw = mp.mpf("0.7170523863449")
    Pw, _, _ = eval_P(xw, alp, groups, rg)
    ratio = (Pw - Ps) / (xw - xstar) ** 2
    assert mp.mpf("19.549064") < ratio < mp.mpf("19.5490645078")
    assert Pw - Ps < mp.mpf("0.05")
    print(f"[PASS] x*={mp.nstr(xstar, 18)}, e*={mp.nstr(Ps, 22)}, P''(x*)={mp.nstr(Ppps, 10)}")
    print(f"[PASS] witness x=0.7170523863449: P-e*={mp.nstr(Pw-Ps, 16)}, ratio={mp.nstr(ratio, 14)}")
    print("ALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
