#!/usr/bin/env python3
"""Independent verification of Fizeau drag (with Daimon & Masumura 2007 Sellmeier
dispersion), 3D Ungar gyrogroup SO(3, Q) Thomas-Wigner rotations & accidental
orthogonal associativity trap, Sagnac anisotropy, Schwarzschild/Shapiro delay,
superluminal jets, grid-budget breakdown (N>=999), and exhaustive u8 floor_impl
& round_clamp arithmetic defects (legacy-2ea1ef440f9b).

Pure Python stdlib; zero third-party dependencies.
"""

from fractions import Fraction as F
import itertools
import math

C_SI = 299_792_458
R_E = 6_378_137.0
OM_E = 7.2921150e-5
GM_SUN = 1.3271244e20
R_SUN = 6.957e8
AU = 149_597_870_700.0
U32_MAX = (1 << 32) - 1
U64_MAX = (1 << 64) - 1

# Daimon & Masumura (2007) Appl. Opt. 46(18), 3811-3820 (20.0 C water)
SELLMEIER_20C = (
    (5.684027565e-1, 5.101829712e-3),
    (1.726177391e-1, 1.821153936e-2),
    (2.086189578e-2, 2.620722293e-2),
    (1.130748688e-1, 1.069792721e1),
)


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def n_dndlam(lam_um):
    l2 = lam_um * lam_um
    n2 = 1.0 + sum(a * l2 / (l2 - b) for a, b in SELLMEIER_20C)
    n = math.sqrt(n2)
    dn2 = sum(-2.0 * a * b * lam_um / ((l2 - b) ** 2) for a, b in SELLMEIER_20C)
    return n, dn2 / (2.0 * n)


def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def n2_3(a):
    return dot3(a, a)


def rsqrt(q):
    rn, rd = math.isqrt(q.numerator), math.isqrt(q.denominator)
    check(rn * rn == q.numerator and rd * rd == q.denominator, f"non-rational sqrt {q}")
    return F(rn, rd)


def gam(u):
    return rsqrt(F(1) / (1 - n2_3(u)))


def add3(u, v):
    gu = gam(u)
    uv = dot3(u, v)
    k = (gu / (1 + gu)) * uv
    d = 1 + uv
    return tuple((u[i] + v[i] / gu + k * u[i]) / d for i in range(3))


def boost(u):
    g = gam(u)
    u2 = n2_3(u)
    m = [[F(0)] * 4 for _ in range(4)]
    m[0][0] = g
    for i in range(3):
        m[0][i + 1] = m[i + 1][0] = g * u[i]
    for i in range(3):
        for j in range(3):
            d = F(1) if i == j else F(0)
            m[i + 1][j + 1] = d + (g - 1) * (u[i] * u[j] / u2) if u2 != 0 else d
    return m


def mm(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mv3(r, v):
    return tuple(sum(r[i][j] * v[j] for j in range(3)) for i in range(3))


def gyr(u, v):
    uv = add3(u, v)
    p = mm(boost(tuple(-x for x in uv)), mm(boost(u), boost(v)))
    check(p[0] == [F(1), F(0), F(0), F(0)], "gyr row 0")
    check([p[i][0] for i in range(4)] == [F(1), F(0), F(0), F(0)], "gyr col 0")
    r = [[p[i + 1][j + 1] for j in range(3)] for i in range(3)]
    rt = [[r[j][i] for j in range(3)] for i in range(3)]
    ident = [[F(1 if i == j else 0) for j in range(3)] for i in range(3)]
    det = (r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
           - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
           + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]))
    check(mm(rt, r) == ident and det == F(1), "SO(3,Q)")
    return r


def shapiro_quad(r0, rend, rs, n=4000):
    xm = math.acosh(rend / r0)
    h = xm / n
    f0 = 1.0 - rs / r0

    def ig(x):
        if x == 0.0:
            return (r0 / math.sqrt(f0 * (1.0 - 1.5 * rs / r0)) - r0) / C_SI
        ch, sh = math.cosh(x), math.sinh(x)
        fr = 1.0 - rs / (r0 * ch)
        g = 1.0 - fr / (ch * ch * f0)
        return (r0 * sh / (fr * math.sqrt(g)) - r0 * ch) / C_SI

    acc = ig(0.0) + ig(xm)
    for i in range(1, n):
        acc += (4.0 if i % 2 else 2.0) * ig(i * h)
    return acc * h / 3.0


def main():
    print("=== 1. Fizeau Drag & Water Dispersion ===")
    u_w = F(3, 4)
    v10 = F(10, C_SI)
    w_e = (u_w + v10) / (1 + u_w * v10)
    dw_e = w_e - u_w
    err_dw = (v10 - dw_e) / dw_e
    err_tot = ((u_w + v10) - w_e) / w_e
    vf = F(1, 1000)
    wef = (u_w + vf) / (1 + u_w * vf)
    err_dwf = (vf - (wef - u_w)) / (wef - u_w)
    check(err_tot < F(1, 10_000_000) and abs(float(err_dw) - 9/7) < 1e-7 and err_dwf == F(2253, 1750), "Fizeau")
    print(f"  n=4/3, v=10 m/s: tot_err={float(err_tot):.3e}, shift_err={float(err_dw)*100:+.6f}% (lim +9/7=+128.571429%)")
    print(f"  n=4/3, v=1e-3c (passes 1e-3 budget): shift_err={err_dwf} ({float(err_dwf)*100:+.4f}%)")
    b10 = 10.0 / C_SI
    g10 = 1.0 / math.sqrt(1.0 - b10 * b10)
    for lbl, lam in [("Na-D 589.3 nm", 0.5893), ("Hg-g 435.8 nm", 0.4358), ("HeNe 632.8 nm", 0.6328)]:
        n0, dndl = n_dndlam(lam)
        f0 = 1.0 - 1.0 / (n0 * n0)
        fl = f0 - (lam / n0) * dndl
        lo, hi = n0 - 1e-5, n0 + 1e-5
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            np_, _ = n_dndlam(lam / (g10 * (1.0 - b10 * mid)))
            npl, _ = n_dndlam(lam / (g10 * (1.0 - b10 * lo)))
            if ((lo - b10) / (1 - b10 * lo) - npl) * ((mid - b10) / (1 - b10 * mid) - np_) <= 0:
                hi = mid
            else:
                lo = mid
        neff = 0.5 * (lo + hi)
        f4 = (C_SI / neff - C_SI / n0) / 10.0
        print(f"  {lbl}: n={n0:.6f}, f0={f0:.6f}, fL={fl:.6f} ({(fl/f0-1)*100:+.2f}%), 4-vec diff={f4-fl:+.1e}")

    print("\n=== 2. 3D Ungar Gyrogroup, Thomas-Wigner & Accidental Orthogonal Trap ===")
    u3 = (F(3, 5), F(0), F(0))
    v3 = (F(0), F(4, 5), F(0))
    vob = (F(9, 25), F(12, 25), F(0))
    wo = (F(0), F(0), F(12, 13))
    wt = (F(2, 5), F(2, 5), F(1, 5))
    r1 = gyr(u3, v3)
    r2 = gyr(u3, vob)
    check(r1[0][0] == F(35, 37) and r1[0][1] == F(12, 37) and add3(u3, v3) == mv3(r1, add3(v3, u3)), "TW right")
    check(r2[0][0] == F(143, 145) and r2[0][1] == F(24, 145), "TW oblique")
    print(f"  Right (3/5,4/5): cos={r1[0][0]}, sin={r1[0][1]}, th={math.degrees(math.acos(float(r1[0][0]))):.6f} deg")
    print(f"  Oblique (3/5,3/5,phi=acos(3/5)): cos={r2[0][0]}, sin={r2[0][1]}, th={math.degrees(math.acos(float(r2[0][0]))):.6f} deg")
    om = {"u": u3, "v": v3, "w": wo}
    ov, os_ = set(), set()
    for a, b, c in itertools.permutations(("u", "v", "w")):
        l = add3(add3(om[a], om[b]), om[c])
        r = add3(om[a], add3(om[b], om[c]))
        check(l == r, "orth assoc")
        ov.add(l); os_.add(n2_3(l))
    print(f"  Orthogonal triple: ALL 6 perm associative, {len(ov)} vecs, {len(os_)} speed (gamma={gam(next(iter(ov)))})")
    tm = {"u": u3, "v": v3, "w": wt}
    tv, tg = set(), set()
    for a, b, c in itertools.permutations(("u", "v", "w")):
        l = add3(add3(tm[a], tm[b]), tm[c])
        r = add3(tm[a], add3(tm[b], tm[c]))
        check(l != r and r == add3(add3(tm[a], tm[b]), mv3(gyr(tm[a], tm[b]), tm[c])), "gyroassoc")
        tv.add(l); tv.add(r); tg.add(gam(l)); tg.add(gam(r))
    lt, rt = add3(add3(u3, v3), wt), add3(u3, add3(v3, wt))
    ang = math.degrees(math.acos(float(dot3(lt, rt)) / math.sqrt(float(n2_3(lt) * n2_3(rt)))))
    dspd = abs(math.sqrt(float(n2_3(lt))) - math.sqrt(float(n2_3(rt))))
    print(f"  Tilted triple: {len(tv)} distinct vecs, gammas={sorted(tg)}, angle={ang:.6f} deg, dspd={dspd:.6f} c")

    print("\n=== 3. Sagnac, Schwarzschild/Shapiro & Superluminal Jets ===")
    be = OM_E * R_E / C_SI
    dt_sag = (4.0 * math.pi * R_E**2 * OM_E / C_SI**2) / math.sqrt(1.0 - be**2)
    print(f"  Earth Sagnac: 2-way={dt_sag*1e9:.4f} ns, 1-way={0.5*dt_sag*1e9:.4f} ns ({C_SI*0.5*dt_sag:.3f} m)")
    rs = 2.0 * GM_SUN / C_SI**2
    re, rv = AU, 0.723332 * AU
    dt_iso = (2.0 * rs / C_SI) * math.log((re + math.sqrt(re**2 - R_SUN**2)) * (rv + math.sqrt(rv**2 - R_SUN**2)) / R_SUN**2)
    dt_1pn = dt_iso + (rs / C_SI) * (math.sqrt((re - R_SUN) / (re + R_SUN)) + math.sqrt((rv - R_SUN) / (rv + R_SUN)))
    dt_q = 2.0 * (shapiro_quad(R_SUN, re, rs) + shapiro_quad(R_SUN, rv, rs))
    print(f"  Shapiro Earth-Venus: quad={dt_q*1e6:.4f} us, 1PN={dt_1pn*1e6:.4f} us, iso={dt_iso*1e6:.4f} us (rs={rs:.3f} m)")
    print(f"  Jets: b=4/5->{F(4,5)*F(3,5)/(1-F(16,25))}c, b=12/13->{F(12,13)*F(5,13)/(1-F(144,169))}c, b=0.99->{0.99/math.sqrt(1-0.99**2):.4f}c, b=0.995->{0.995/math.sqrt(1-0.995**2):.4f}c")

    print("\n=== 4. Grid Budget Breakdown, Opposite Sign, Floor_impl & Overflow Ceilings ===")
    nl = next(n for n in range(256, 2500) if 1000 * (n - 1) <= n * n)
    ns = next(n for n in range(256, 2500) if 1000 * 2 * (n - 1) <= n * n)
    print(f"  First G>=c grid: N={nl}; first G>c grid: N={ns}")
    for kb in (8, 10, 11, 12, 16):
        ng = 1 << kb
        th = (ng * ng) // 1000
        ge, gt, mg = set(), set(), F(0)
        for q in range(1, ng // 2 + 1):
            pm = min(ng - 1, th // q)
            for p in range(ng - q, pm + 1):
                ge.add((p, q)); ge.add((q, p))
                mg = max(mg, F(p + q, ng))
                if p + q > ng:
                    gt.add((p, q)); gt.add((q, p))
        print(f"  u{kb:2d} (N={ng:5d}): G>=c={len(ge):4d}, G>c={len(gt):4d}, maxG={mg if ge else 'none'}")

    a_o, b_o = F(255, 256), F(-254, 256)
    e_o = (a_o + b_o) / (1 + a_o * b_o)
    print(f"  Opp sign (255/256,-254/256): G={a_o+b_o}, E={e_o} ({float(e_o):.6f}c), E/G={float(e_o/(a_o+b_o)):.2f}x")

    # u8 floor_impl & round_clamp (fast lookup tables)
    tf = [[(65536 * (x + y)) // (65536 + x * y) for y in range(256)] for x in range(256)]
    tr = [[min(255, (131072 * (x + y) + 65536 + x * y) // (2 * (65536 + x * y))) for y in range(256)] for x in range(256)]
    stag = sum(1 for x in range(256) for y in range(1, 256) if tf[x][y] == x)
    id1 = sum(1 for y in range(1, 256) if tf[y][1] == y)
    abs255 = sum(1 for y in range(1, 256) if tf[255][y] == 255)
    inv_f = sum(1 for x in range(1, 256) for y in range(1, 256)
                if ((65536 * (tf[x][y] - y)) // (65536 - tf[x][y] * y) if tf[x][y] >= y
                    else -((-65536 * (tf[x][y] - y)) // (65536 - tf[x][y] * y))) != x)
    xit, xex = 0, F(0)
    for _ in range(256):
        xit = tf[xit][1]
        xex = (xex + F(1, 256)) / (1 + xex * F(1, 256))
    print(f"  floor_impl u8: id1={id1}/255, abs255={abs255}/255, stag={stag}/65280, iter256={xit}/256 vs {float(xex):.6f}c, inv_fail={inv_f}/65025")

    # Exact associativity check over sampled? No, 256^3 in Python is ~1-2s! Let's run it exact.
    fl_bad = rc_bad = 0
    fl_min = (1000, None)
    for x in range(256):
        tfx, trx = tf[x], tr[x]
        for y in range(256):
            tfxy, tfy = tf[tfx[y]], tf[y]
            trxy, try_ = tr[trx[y]], tr[y]
            for z in range(256):
                if tfxy[z] != tfx[tfy[z]]:
                    fl_bad += 1
                    if x + y + z < fl_min[0]:
                        fl_min = (x + y + z, (x, y, z, tfxy[z], tfx[tfy[z]]))
                if trxy[z] != trx[try_[z]]:
                    rc_bad += 1
    print(f"  256^3 assoc fails: floor={fl_bad} ({fl_bad/256**3*100:.2f}%, min={fl_min[1]}), round_clamp={rc_bad} ({rc_bad/256**3*100:.2f}%)")

    def max_n(fn, lim):
        lo, hi = 1, int(lim ** (1 / 3)) + 16
        while lo < hi:
            m = (lo + hi + 1) // 2
            if fn(m) <= lim: lo = m
            else: hi = m - 1
        return lo

    print(f"  u32 max safe N: floor/ens={max_n(lambda n:(2*n-2)*n*n, U32_MAX)}, round={max_n(lambda n:4*n**3-2*n*n-2*n+1, U32_MAX)}")
    print(f"  u64 max safe N: floor/ens={max_n(lambda n:(2*n-2)*n*n, U64_MAX)}, round={max_n(lambda n:4*n**3-2*n*n-2*n+1, U64_MAX)}")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
