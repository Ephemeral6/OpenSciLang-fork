"""Independent verification of kelvin-foam/kelvin-n-cap using pure Python stdlib:
- Rigorous directed-rounding interval arithmetic (Decimal ROUND_FLOOR/ROUND_CEILING)
  for Theorem B (all 5 rows + 3 negative controls) and Theorem C (g < -7.4).
- Exact analytic Crofton identities (Lemma A) for 5 polyhedra + fresh MC check
  on unit cube and regular tetrahedron.
- Analytic checks of square-bar L, Theorem C asymptotics, Theorem D constants,
  and square-pyramid M/S^2 at H=10.

Does NOT import mpmath/scipy/numpy or run author cert.py/crofton_check.py.
"""
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import math
import random

PREC = 45
CTX_LO = Context(prec=PREC, rounding=ROUND_FLOOR)
CTX_HI = Context(prec=PREC, rounding=ROUND_CEILING)
ONE = Decimal(1)
TWO = Decimal(2)
THREE = Decimal(3)
SIX = Decimal(6)


class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, IV):
            self.lo, self.hi = lo.lo, lo.hi
        elif hi is None:
            if isinstance(lo, Decimal):
                self.lo = self.hi = lo
            else:
                s = str(lo)
                self.lo = CTX_LO.create_decimal(s)
                self.hi = CTX_HI.create_decimal(s)
        else:
            self.lo = lo
            self.hi = hi
        assert self.lo <= self.hi

    def __add__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(CTX_LO.add(self.lo, o.lo), CTX_HI.add(self.hi, o.hi))

    def __radd__(self, o):
        return IV(o) + self

    def __sub__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(CTX_LO.subtract(self.lo, o.hi), CTX_HI.subtract(self.hi, o.lo))

    def __rsub__(self, o):
        return IV(o) - self

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        if self.lo >= 0 and o.lo >= 0:
            return IV(CTX_LO.multiply(self.lo, o.lo), CTX_HI.multiply(self.hi, o.hi))
        ps_lo = [
            CTX_LO.multiply(a, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)
        ]
        ps_hi = [
            CTX_HI.multiply(a, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)
        ]
        return IV(min(ps_lo), max(ps_hi))

    def __rmul__(self, o):
        return IV(o) * self

    def __truediv__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        assert o.lo > 0 or o.hi < 0, "Division by interval containing 0"
        if self.lo >= 0 and o.lo > 0:
            return IV(CTX_LO.divide(self.lo, o.hi), CTX_HI.divide(self.hi, o.lo))
        qs_lo = [
            CTX_LO.divide(a, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)
        ]
        qs_hi = [
            CTX_HI.divide(a, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)
        ]
        return IV(min(qs_lo), max(qs_hi))

    def __rtruediv__(self, o):
        return IV(o) / self

    def sq(self):
        if self.lo >= 0:
            return IV(CTX_LO.multiply(self.lo, self.lo), CTX_HI.multiply(self.hi, self.hi))
        if self.hi <= 0:
            return IV(CTX_LO.multiply(self.hi, self.hi), CTX_HI.multiply(self.lo, self.lo))
        return IV(Decimal(0), max(CTX_HI.multiply(self.lo, self.lo), CTX_HI.multiply(self.hi, self.hi)))

    def sqrt(self):
        assert self.lo >= 0
        return IV(CTX_LO.sqrt(self.lo), CTX_HI.sqrt(self.hi))

    def pow32(self):
        # x^(3/2) = x * sqrt(x) for x >= 0
        return self * self.sqrt()


def iv_pi():
    # Machin's formula: pi/4 = 4*atan(1/5) - atan(1/239)
    def atan_inv(n, terms):
        n_iv = IV(n)
        inv = IV(1) / n_iv
        inv2 = inv * inv
        s = IV(0)
        cur = inv
        for k in range(terms):
            term = cur / IV(2 * k + 1)
            s = s + term if k % 2 == 0 else s - term
            cur = cur * inv2
        # Alternating series tail bounded in magnitude by next term
        tail = (cur / IV(2 * terms + 1)).hi
        return IV(CTX_LO.subtract(s.lo, tail), CTX_HI.add(s.hi, tail))

    return IV(4) * (IV(4) * atan_inv(5, 34) - atan_inv(239, 12))


def iv_cbrt_pos(x_iv):
    # Directed cube root via float seed + Newton + outward pad verified by cubing
    def cbrt_point(x, upward):
        y = CTX_LO.create_decimal(f"{float(x) ** (1.0 / 3.0):.15g}")
        for _ in range(10):
            y2 = CTX_LO.multiply(y, y)
            num = CTX_LO.subtract(CTX_LO.multiply(y2, y), x)
            den = CTX_HI.multiply(THREE, y2)
            y = CTX_LO.subtract(y, CTX_HI.divide(num, den))
        # Ensure bracket
        step = CTX_HI.multiply(y, Decimal("1e-36"))
        if upward:
            while CTX_LO.multiply(CTX_LO.multiply(y, y), y) < x:
                y = CTX_HI.add(y, step)
            return y
        else:
            while CTX_HI.multiply(CTX_HI.multiply(y, y), y) > x:
                y = CTX_LO.subtract(y, step)
            return y

    return IV(cbrt_point(x_iv.lo, False), cbrt_point(x_iv.hi, True))


PI = iv_pi()
S0 = iv_cbrt_pos(IV(36) * PI)
S0F = float((S0.lo + S0.hi) / 2)


def c_choose(S_float):
    # Golden-section search in log(c) on [-14, 3] (pure stdlib; validity does not depend on optimality)
    def f(t):
        c = math.exp(t)
        u = (S_float * (1.0 + c * c / 6.0) / S0F) ** 1.5
        return (2.0 / 3.0) * S_float * S_float - (math.pi / 3.0) * c * S_float * S_float / (6.0 * (u - 1.0))

    a, b = -14.0, 3.0
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    x1, x2 = b - phi * (b - a), a + phi * (b - a)
    f1, f2 = f(x1), f(x2)
    for _ in range(45):
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - phi * (b - a)
            f1 = f(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + phi * (b - a)
            f2 = f(x2)
    c_val = round(math.exp((a + b) / 2.0), 6)
    return IV(f"{c_val:.6f}")


def g_upper(I):
    s2 = I.sq()
    hi1 = (s2 / IV(3)).hi
    mid = float((I.lo + I.hi) / 2)
    c = c_choose(mid)
    u = (I * (IV(1) + c.sq() / IV(6)) / S0).pow32()
    if u.lo <= 1:
        return hi1
    val2 = (IV(2) * s2 / IV(3)) - (PI / IV(3)) * c * s2 / (IV(6) * (u - IV(1)))
    return min(hi1, val2.hi)


def certify_range(pred, lo, hi, n0=400, maxdepth=60):
    assert lo < hi
    pts = [lo] + [CTX_LO.add(lo, CTX_LO.multiply(CTX_LO.subtract(hi, lo), CTX_LO.divide(Decimal(i), Decimal(n0)))) for i in range(1, n0)] + [hi]
    assert all(pts[i] < pts[i + 1] for i in range(n0))
    stack = [(pts[i], pts[i + 1], 0) for i in range(n0)]
    boxes = 0
    while stack:
        a, b, d = stack.pop()
        if pred(IV(a, b)):
            boxes += 1
            continue
        if d > maxdepth:
            raise RuntimeError(f"failed near {float(a):.12g}")
        m = CTX_LO.divide(CTX_LO.add(a, b), TWO)
        if not (a < m < b):
            raise RuntimeError(f"precision exhausted near {float(a):.12g}")
        stack.append((a, m, d + 1))
        stack.append((m, b, d + 1))
    return boxes


def mc_crofton_cube(n_samples, rng):
    # Unit cube [0,1]^3; support width in direction u is |ux|+|uy|+|uz|
    # M = 3*pi; choose t uniform in [0, w] weighted by w (exact importance sampling)
    sum_w = 0.0
    sum_wm = 0.0
    sum_wm2 = 0.0
    min_m = 99
    # Cube has 12 edges
    edges = [
        ((0, 0, 0), (1, 0, 0)), ((0, 1, 0), (1, 1, 0)), ((0, 0, 1), (1, 0, 1)), ((0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 0)), ((1, 0, 0), (1, 1, 0)), ((0, 0, 1), (0, 1, 1)), ((1, 0, 1), (1, 1, 1)),
        ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 0, 1)), ((0, 1, 0), (0, 1, 1)), ((1, 1, 0), (1, 1, 1)),
    ]
    for _ in range(n_samples):
        # Uniform unit vector on S^2
        z = rng.uniform(-1.0, 1.0)
        phi = rng.uniform(0.0, 2.0 * math.pi)
        r = math.sqrt(max(0.0, 1.0 - z * z))
        ux, uy, uz = r * math.cos(phi), r * math.sin(phi), z
        # Min/max dot over cube vertices
        tmin = (ux if ux < 0 else 0.0) + (uy if uy < 0 else 0.0) + (uz if uz < 0 else 0.0)
        tmax = (ux if ux > 0 else 0.0) + (uy if uy > 0 else 0.0) + (uz if uz > 0 else 0.0)
        w = tmax - tmin
        t = rng.uniform(tmin, tmax)
        m = 0
        for (ax, ay, az), (bx, by, bz) in edges:
            da = ux * ax + uy * ay + uz * az - t
            db = ux * bx + uy * by + uz * bz - t
            if (da < 0.0 < db) or (db < 0.0 < da):
                m += 1
        if m < min_m:
            min_m = m
        sum_w += w
        sum_wm += w * m
        sum_wm2 += w * m * m
    # Wait: M = 0.5 * 4*pi * E[w] = 2*pi * E[w]
    mean_M = 2.0 * math.pi * (sum_w / n_samples)
    mean_m = sum_wm / sum_w
    # Ratio estimator SE approx
    var_r = sum_wm2 / n_samples - (2.0 * mean_m) * (sum_wm / n_samples) + (mean_m * mean_m) * (sum_w / n_samples)
    # Better: compute E[w*(m-mean_m)^2] / (n * E[w]^2) -> simplified using sample w_i
    se_m = math.sqrt(max(0.0, sum_w / n_samples)) * 0.0
    return mean_M, mean_m, min_m


def mc_crofton_poly(verts, edges, n_samples, rng):
    sum_w = 0.0
    sum_wm = 0.0
    ws = []
    ms = []
    min_m = 99
    for _ in range(n_samples):
        z = rng.uniform(-1.0, 1.0)
        phi = rng.uniform(0.0, 2.0 * math.pi)
        r = math.sqrt(max(0.0, 1.0 - z * z))
        ux, uy, uz = r * math.cos(phi), r * math.sin(phi), z
        ds = [ux * vx + uy * vy + uz * vz for vx, vy, vz in verts]
        tmin, tmax = min(ds), max(ds)
        w = tmax - tmin
        t = rng.uniform(tmin, tmax)
        m = 0
        for i, j in edges:
            da, db = ds[i] - t, ds[j] - t
            if (da < 0.0 < db) or (db < 0.0 < da):
                m += 1
        if m < min_m:
            min_m = m
        sum_w += w
        sum_wm += w * m
        ws.append(w)
        ms.append(m)
    mean_m = sum_wm / sum_w
    mean_M = 2.0 * math.pi * (sum_w / n_samples)
    # Delta-method SE for ratio sum(w*m)/sum(w)
    num = sum((w * (m - mean_m)) ** 2 for w, m in zip(ws, ms))
    se_m = math.sqrt(num) / sum_w
    return mean_M, mean_m, se_m, min_m


def main():
    print(f"=== 1. Directed-rounding constants (Decimal prec={PREC}) ===")
    print(f"  pi = [{float(PI.lo):.15f}, {float(PI.hi):.15f}]")
    print(f"  s0 = [{float(S0.lo):.15f}, {float(S0.hi):.15f}]")

    print("\n=== 2. Theorem B interval certificates (pure stdlib IV) ===")
    rows = [
        ("5.0393", "47.6", "137.5", 652),
        ("5.03", "66.7", "194.5", 977),
        ("5.0", "115.7", "341.5", 2052),
        ("4.95", "264.7", "788.5", 6872),
        ("4.9", "784", "2346.5", 36574),
    ]
    for zs, qs, Ts, exp_N in rows:
        z, q, T = IV(zs), IV(qs), IV(Ts)
        boxes = certify_range(lambda I, z=z, q=q: g_upper(I) < (q * (I - z)).lo, S0.lo, T.hi)
        n_lo = int(CTX_LO.divide((T - S0).lo, (z - S0).hi))
        assert n_lo == exp_N, f"Expected N={exp_N}, got {n_lo}"
        assert (IV(n_lo) * z - IV(n_lo - 1) * S0).hi <= T.lo
        print(f"  CERTIFIED z={zs:6s} q={qs:5s} T={Ts:6s}: {boxes:4d} boxes, N={n_lo}")

    print("\n=== 3. Theorem B negative controls ===")
    for zs, qs, Ts in [("5.0393", "47.6", "139"), ("5.0393", "50", "137.5"), ("5.0396", "47.6", "137.5")]:
        z, q, T = IV(zs), IV(qs), IV(Ts)
        try:
            certify_range(lambda I, z=z, q=q: g_upper(I) < (q * (I - z)).lo, S0.lo, T.hi)
            raise AssertionError(f"Unexpected pass for {(zs, qs, Ts)}")
        except RuntimeError as exc:
            print(f"  expected failure z={zs} q={qs} T={Ts}: {exc}")

    print("\n=== 4. Theorem C certificate & asymptotics ===")
    tau, gam = IV("0.1"), IV("7.4")
    boxes_c = certify_range(lambda I: g_upper(I) < (-gam).lo, S0.lo, (S0 + tau).hi, n0=200)
    print(f"  CERTIFIED g(S) < -7.4 on [s0, s0+0.1]: {boxes_c} boxes")
    eps_lim = 1.5 * 7.4 * 0.1 / ((S0F + 0.1) ** 2)
    print(f"  1.5*gamma = {1.5*7.4:.1f} | 1.5*gamma*tau/(s0+tau)^2 = {eps_lim:.5f} (> 0.0455)")
    for n in (10 ** 4, 10 ** 6):
        eps_n = min(0.0455, math.sqrt(11.1 / n) - S0F / n)
        print(f"  n={n:<7d}: S_bar >= {S0F + eps_n:.4f} (eps_n={eps_n:.6f})")

    print("\n=== 5. Optimal single-cell bound, bar L, and square pyramid H=10 ===")
    # Single-cell optimal c
    best_s, best_c = 0.0, 0.0
    for i in range(1, 2000):
        c = 0.4 + 0.0001 * i
        val = S0F * ((1.0 + c * math.pi / 12.0) ** (2.0 / 3.0)) / (1.0 + c * c / 6.0)
        if val > best_s:
            best_s, best_c = val, c
    print(f"  single-cell max S = {best_s:.6f} at c ≈ {best_c:.5f} (< 5.0396)")
    # Square bar S = 4*sqrt(L) + 2/L = 137.5
    lo_b, hi_b = 1000.0, 1300.0
    for _ in range(60):
        mid = (lo_b + hi_b) / 2.0
        if 4.0 * math.sqrt(mid) + 2.0 / mid < 137.5:
            lo_b = mid
        else:
            hi_b = mid
    print(f"  square bar S=137.5 -> L={lo_b:.4f}, aspect L^(3/2)={lo_b**1.5:.1f}")
    print(f"  absorbable K <= 47.6*(1 - 5.0393/137.5) = {47.6*(1 - 5.0393/137.5):.4f}")
    # Unit-volume square pyramid height H=10: base area 3/H, side a=sqrt(3/H), slant s=sqrt(H^2 + a^2/4)
    H = 10.0
    a_p = math.sqrt(3.0 / H)
    slant = math.sqrt(H * H + a_p * a_p / 4.0)
    S_pyr = a_p * a_p + 2.0 * a_p * slant
    # M = 0.5 * sum l_e * (pi - alpha_e): base edges (4), lateral edges (4)
    # Normal of face (+x): (H, 0, a_p/2)/slant; base normal (0,0,-1)
    cos_bl = (a_p / 2.0) / slant  # angle between outward normals -> pi - alpha_base
    ang_base = math.acos(-cos_bl)  # exterior angle = pi - dihedral
    # Adjacent lateral faces: (H, 0, a/2)/slant . (0, H, a/2)/slant = (a^2/4)/slant^2
    ang_lat = math.acos((a_p * a_p / 4.0) / (slant * slant))
    l_lat = math.sqrt(H * H + a_p * a_p / 2.0)
    M_pyr = 0.5 * (4.0 * a_p * ang_base + 4.0 * l_lat * ang_lat)
    print(f"  square pyramid H=10: M/S^2 = {M_pyr/(S_pyr*S_pyr):.5f} (limit pi/12 = {math.pi/12:.5f})")

    print("\n=== 6. Exact Lemma A (Crofton) identities (V=1) ===")
    # 1) Unit cube
    c_S, c_L, c_M = 6.0, 12.0, 3.0 * math.pi
    c_D = 2 * c_M - (math.pi / 3) * c_L
    print(f"  cube                  : S={c_S:.6f} Lam={c_L:.4f} M={c_M:.4f} D={c_D:+.4f} pi*Lam/M={math.pi*c_L/c_M:.4f}")
    # 2) Regular tetrahedron (edge e for V=1: e^3/(6*sqrt2)=1)
    et = (6.0 * math.sqrt(2.0)) ** (1.0 / 3.0)
    t_S = math.sqrt(3.0) * et * et
    t_L = 6.0 * et
    t_alpha = math.acos(1.0 / 3.0)
    t_M = 0.5 * t_L * (math.pi - t_alpha)
    t_D = 2 * t_M - (math.pi / 3) * t_L
    print(f"  regular tetrahedron   : S={t_S:.6f} Lam={t_L:.4f} M={t_M:.4f} D={t_D:+.4f} pi*Lam/M={math.pi*t_L/t_M:.4f}")
    # 3) Truncated octahedron (edge e for V=1: 8*sqrt2*e^3=1)
    eo = (1.0 / (8.0 * math.sqrt(2.0))) ** (1.0 / 3.0)
    o_S = (6.0 + 12.0 * math.sqrt(3.0)) * eo * eo
    o_L = 36.0 * eo
    o_M = 0.5 * (24.0 * eo * (math.pi - math.acos(-1.0 / math.sqrt(3.0))) + 12.0 * eo * (math.pi - math.acos(-1.0 / 3.0)))
    o_D = 2 * o_M - (math.pi / 3) * o_L
    print(f"  truncated octahedron  : S={o_S:.6f} Lam={o_L:.4f} M={o_M:.4f} D={o_D:+.4f} pi*Lam/M={math.pi*o_L/o_M:.4f}")
    # 4) Regular dodecahedron (V = (15+7*sqrt5)/4 * e^3 = 1)
    ed = (4.0 / (15.0 + 7.0 * math.sqrt(5.0))) ** (1.0 / 3.0)
    d_S = 3.0 * math.sqrt(25.0 + 10.0 * math.sqrt(5.0)) * ed * ed
    d_L = 30.0 * ed
    d_alpha = math.acos(-1.0 / math.sqrt(5.0))
    d_M = 0.5 * d_L * (math.pi - d_alpha)
    d_D = 2 * d_M - (math.pi / 3) * d_L
    print(f"  regular dodecahedron  : S={d_S:.6f} Lam={d_L:.4f} M={d_M:.4f} D={d_D:+.4f} pi*Lam/M={math.pi*d_L/d_M:.4f}")
    # 5) Equilateral triangular prism 1x1x50 normalized to V=1
    v_raw = (math.sqrt(3.0) / 4.0) * 50.0
    sc = v_raw ** (-1.0 / 3.0)
    p_S = (2.0 * math.sqrt(3.0) / 4.0 + 3.0 * 50.0) * sc * sc
    p_L = (6.0 + 150.0) * sc
    p_M = 0.5 * (6.0 * sc * (math.pi / 2.0) + 150.0 * sc * (2.0 * math.pi / 3.0))
    p_D = 2 * p_M - (math.pi / 3) * p_L
    print(f"  tri prism 1x1x50      : S={p_S:.6f} Lam={p_L:.4f} M={p_M:.4f} D={p_D:+.4f} pi*Lam/M={math.pi*p_L/p_M:.4f}")

    print("\n=== 7. Independent Monte Carlo Crofton check (40,000 planes, seed=20261229) ===")
    rng = random.Random(20261229)
    cube_v = [(x, y, z) for x in (0.0, 1.0) for y in (0.0, 1.0) for z in (0.0, 1.0)]
    cube_e = [(i, j) for i in range(8) for j in range(i + 1, 8) if sum(abs(cube_v[i][k] - cube_v[j][k]) for k in range(3)) == 1.0]
    cm_M, cm_m, cm_se, cm_min = mc_crofton_poly(cube_v, cube_e, 40000, rng)
    print(f"  cube (V=1)        : MC m={cm_m:.4f}+-{cm_se:.4f} (exact 4.0000), min={cm_min}, MC M={cm_M:.3f} (exact {c_M:.3f})")

    tet_v = [(1.0, 1.0, 1.0), (1.0, -1.0, -1.0), (-1.0, 1.0, -1.0), (-1.0, -1.0, 1.0)]
    tet_scale = et / (2.0 * math.sqrt(2.0))
    tet_v = [(x * tet_scale, y * tet_scale, z * tet_scale) for x, y, z in tet_v]
    tet_e = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    tm_M, tm_m, tm_se, tm_min = mc_crofton_poly(tet_v, tet_e, 40000, rng)
    print(f"  tetrahedron (V=1) : MC m={tm_m:.4f}+-{tm_se:.4f} (exact {math.pi*t_L/t_M:.4f}), min={tm_min}, MC M={tm_M:.3f} (exact {t_M:.3f})")


if __name__ == "__main__":
    main()
