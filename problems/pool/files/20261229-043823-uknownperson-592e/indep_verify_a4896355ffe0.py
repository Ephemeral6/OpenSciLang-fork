"""Independent verification script for pool/legacy-a4896355ffe0
(Newton's Principia Corollary I counterexamples and kernel/newton + kernel/newton_io audit).

Single-threaded, stdlib-only, low memory (<50 MB), fast (<10 s).
Does NOT execute any author code. Reads only kernel source logic to reproduce corpus counts independently.
"""

from fractions import Fraction
import math


def matmul3(a, b):
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def transpose3(a):
    return tuple(tuple(a[j][i] for j in range(3)) for i in range(3))


def rot_x(th):
    c, s = math.cos(th), math.sin(th)
    return ((1.0, 0.0, 0.0), (0.0, c, -s), (0.0, s, c))


def rot_y(th):
    c, s = math.cos(th), math.sin(th)
    return ((c, 0.0, s), (0.0, 1.0, 0.0), (-s, 0.0, c))


def rodrigues(axis, ang):
    x, y, z = axis
    c, s = math.cos(ang), math.sin(ang)
    t = 1.0 - c
    return (
        (t * x * x + c, t * x * y - s * z, t * x * z + s * y),
        (t * x * y + s * z, t * y * y + c, t * y * z - s * x),
        (t * x * z - s * y, t * y * z + s * x, t * z * z + c),
    )


def rot_angle_deg(m):
    tr = m[0][0] + m[1][1] + m[2][2]
    return math.degrees(math.acos(max(-1.0, min(1.0, 0.5 * (tr - 1.0)))))


def rk4_quad(fx, fy, c=1.0, m=1.0, T=20.0, n=4000):
    h = T / n
    vx = vy = rx = ry = 0.0
    for _ in range(n):
        def f(x, y, u, v):
            sp = math.hypot(u, v)
            return u, v, (fx - c * sp * u) / m, (fy - c * sp * v) / m
        k1 = f(rx, ry, vx, vy)
        k2 = f(rx + 0.5*h*k1[0], ry + 0.5*h*k1[1], vx + 0.5*h*k1[2], vy + 0.5*h*k1[3])
        k3 = f(rx + 0.5*h*k2[0], ry + 0.5*h*k2[1], vx + 0.5*h*k2[2], vy + 0.5*h*k2[3])
        k4 = f(rx + h*k3[0], ry + h*k3[1], vx + h*k3[2], vy + h*k3[3])
        rx += (h / 6.0) * (k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
        ry += (h / 6.0) * (k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
        vx += (h / 6.0) * (k1[2] + 2*k2[2] + 2*k3[2] + k4[2])
        vy += (h / 6.0) * (k1[3] + 2*k2[3] + 2*k3[3] + k4[3])
    return rx, ry, vx, vy


def is_perf_sq(n):
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def count_int_norm_vectors(lo, hi):
    """Exact count of (x, y) in [lo, hi]^2 with x^2 + y^2 a perfect square."""
    mabs = max(abs(lo), abs(hi))
    # Axis points (x, 0) and (0, y), counting (0, 0) once
    pts = set()
    for v in range(lo, hi + 1):
        pts.add((v, 0))
        pts.add((0, v))
    count = len(pts)
    # Primitive Pythagorean triples with legs a = m^2 - n^2, b = 2mn
    max_m = math.isqrt(math.isqrt(2 * mabs * mabs)) + 1
    seen = set()
    for m in range(2, max_m + 1):
        for n in range(1, m):
            if ((m - n) & 1) == 0 or math.gcd(m, n) != 1:
                continue
            a = m * m - n * n
            b = 2 * m * n
            if a > mabs or b > mabs:
                continue
            kmax = min(mabs // a, mabs // b)
            for k in range(1, kmax + 1):
                seen.add((k * a, k * b))
                seen.add((k * b, k * a))
    for ax, ay in seen:
        for sx in (ax, -ax):
            if lo <= sx <= hi:
                for sy in (ay, -ay):
                    if lo <= sy <= hi:
                        count += 1
    return count


def u16_to_i16(u):
    u &= 0xFFFF
    return u - 65536 if u >= 32768 else u


def splitmix64(state):
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return state, (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


def rebuild_corpus():
    """Independently reconstruct the 65,792-frame newton_io corpus from source spec."""
    specs = [
        (3, 0, 0, 4, 0, 0, 1),
        (3, 0, 2, 2, 0, 0, 1),
        (3, 0, -3, 0, 0, 0, 1),
        (3, 4, 6, 8, 0, 0, 1),
        (2, 0, 0, 4, 1, 0, 1),
        (4, 0, -1, -3, 0, 0, 2),
        (-32768, -32768, 0, 0, 0, 0, 1),
        (-32768, -32768, -32768, -32768, 0, 0, 1),
        (-32768, 32767, -32768, -32768, -32768, -32768, 32767),
        (32767, 1, 32766, 1, 0, 0, 1),
        (32767, 32766, 32766, 32765, 0, 0, 1),
        (16385, 16384, 16385, -16386, 0, 0, 1),
        (3, 0, 0, 4, 0, 0, 0),
        (3, 0, 0, 4, 0, 0, -5),
        (0, 0, 0, 0, 0, 0, 1),
        (0, 0, 5, -12, 0, 0, 1),
        (5, -12, 0, 0, 0, 1, 3),
        (32767, 32767, 32767, 32767, 32767, 32767, 32767),
        (-32768, 0, 0, -32768, 0, 0, 1),
        (32767, 0, 0, -32768, 0, 0, 1),
        (1, 0, 0, 1, 0, 0, -32768),
        (1, 0, 0, 1, 0, 0, -1),
        (32767, -32768, -32768, 32767, 0, 0, 1),
        (16385, 16385, 16385, -16385, 0, 0, 1),
        (16385, 16384, 16384, -16385, 0, 0, 1),
        (23171, 23171, 23171, 23171, 0, 0, 1),
        (30000, 1, 29999, 1, 0, 0, 1),
        (32000, 3, 31999, 3, 0, 0, 1),
        (25000, 2, 24999, 2, 0, 0, 1),
        (16386, 16384, 16385, -16387, 0, 0, 1),
        (20001, 20000, 20000, -20001, 0, 0, 1),
        (20001, 20000, 20001, -20002, 0, 0, 1),
    ]
    for k in range(1, 113):
        a = 32767 - k
        specs.append((a, 1, a - 1, 1, 0, 0, 1 + (k % 17)))
        if len(specs) < 256:
            specs.append((a, a - 1, a - 1, a - 2, k % 3, (k + 1) % 3, 1 + (k % 9)))
        if len(specs) >= 256:
            break
    while len(specs) < 256:
        idx = len(specs)
        a = 16385 + (idx - 200) * 17
        specs.append((a, a - 1, a, -(a + 1), 0, 0, 1))

    vals = (-32768, -32767, -25000, -16385, 16385, 25000, 32766, 32767)
    for idx in range(16384):
        kind = idx & 7
        if kind == 0:
            a = 15000 + (idx % 17760)
            b = 1 + ((idx >> 3) % 5)
            specs.append((a, b, a - 1, b, 0, 0, 1 + (idx % 100)))
        elif kind == 1:
            base = 16385 + ((idx >> 3) % 16000)
            delta = (idx >> 6) % 3
            specs.append((base, base - 1, base, -(base + 1) + delta, 0, 0, 1 + (idx % 50)))
        elif kind == 2:
            px = -200 + (idx % 401)
            py = -200 + ((idx * 7) % 401)
            k1 = 1 + ((idx >> 3) % 60)
            k2 = (1 + ((idx >> 6) % 60)) * (1 if (idx & 16) else -1)
            specs.append((px * k1, py * k1, px * k2, py * k2, 0, 0, 1 + (idx % 1000)))
        elif kind == 3:
            vx = -300 + (idx % 601)
            vy = -300 + ((idx * 13) % 601)
            s = 1 + ((idx >> 3) % 50)
            if idx & 8:
                s = -s
            ux = 0 if (idx & 16) else (-100 + (idx % 201))
            uy = 0 if (idx & 16) else (-100 + ((idx * 3) % 201))
            specs.append((vx, vy, -vy * s, vx * s, ux, uy, 1 + (idx % 1000)))
        elif kind == 4:
            vx = vals[idx % 8]
            vy = vals[(idx >> 3) % 8]
            wx = vals[(idx >> 6) % 8]
            wy = vals[(idx >> 9) % 8]
            ux = vals[(idx >> 11) % 8] if (idx & 16) else 0
            uy = vals[(idx >> 12) % 8] if (idx & 32) else 0
            t = 1 + (idx % 32767)
            specs.append((vx, vy, wx, wy, ux, uy, t))
        elif kind == 5:
            vx = -16 + (idx % 33)
            vy = -16 + ((idx >> 3) % 33)
            wx = -16 + ((idx >> 6) % 33)
            wy = -16 + ((idx >> 9) % 33)
            ux = 0 if (idx & 8) else (-4 + ((idx >> 4) % 9))
            uy = 0 if (idx & 16) else (-4 + ((idx >> 7) % 9))
            specs.append((vx, vy, wx, wy, ux, uy, 1 + (idx % 20)))
        elif kind == 6:
            a = 20000 + (idx % 12760)
            specs.append((a, a - 1, a - 1, a - 2, 0, 0, 1 + (idx % 30)))
        else:
            t = 0 if (idx & 8) else -(1 + (idx % 32768))
            specs.append((
                u16_to_i16(idx * 257),
                u16_to_i16(idx * 521),
                u16_to_i16(idx * 769),
                u16_to_i16(idx * 1031),
                u16_to_i16(idx * 17),
                u16_to_i16(idx * 31),
                t,
            ))

    state = 0x1687ABDC1729C001
    for _ in range(49152):
        state, w0 = splitmix64(state)
        state, w1 = splitmix64(state)
        vx = u16_to_i16(w0)
        vy = u16_to_i16(w0 >> 16)
        wx = u16_to_i16(w0 >> 32)
        wy = u16_to_i16(w0 >> 48)
        ux = 0 if ((w1 & 3) == 0) else u16_to_i16(w1 >> 8)
        uy = 0 if ((w1 & 3) == 0) else u16_to_i16(w1 >> 24)
        t = (1 + ((w1 >> 40) % 32767)) if ((w1 & 7) != 0) else -((w1 >> 40) % 32769)
        specs.append((vx, vy, wx, wy, ux, uy, t))
    return specs


def main():
    print("=== 1A. SR force-acceleration deflection ===")
    for br in (Fraction(1, 2), Fraction(3, 5), Fraction(4, 5)):
        g2 = Fraction(1, 1) / (1 - br * br)
        tdt = (g2 - 1) / (g2 + 1)
        print(f"  exact beta={br}: gamma^2={g2}, tan(dtheta)={tdt}")
    for b in (0.10, 0.30, 0.50, 0.60, 0.80, 0.99):
        g = 1.0 / math.sqrt(1.0 - b * b)
        tha = math.degrees(math.atan(g * g))
        dt = tha - 45.0
        mag = math.hypot(g**-3, g**-1) / math.sqrt(2.0)
        ce = 2.0 * math.sin(math.radians(dt) / 2.0)
        print(f"  beta={b:.2f} gamma={g:.4f} theta_a={tha:.4f} dtheta={dt:.4f} mag={mag:.6f} chord={ce:.6f}")

    print("=== 1B. SR finite-duration displacement from rest ===")
    for al in (1.0, 10.0):
        rs = (math.sqrt(1.0 + al * al) - 1.0) / al
        rp = math.sqrt(2.0) * rs
        a12 = math.sqrt(2.0) * al
        rj = (math.sqrt(1.0 + a12 * a12) - 1.0) / a12
        print(f"  alpha={al:.1f}: |B|={rs:.6f} |B+C|={rp:.6f} |D_SR|={rj:.6f} pct={(rj/rp-1)*100:+.4f}%")
    print(f"  alpha->inf: {(1/math.sqrt(2)-1)*100:+.4f}%")

    print("=== 1C. Thomas-Wigner non-commutativity ===")
    br, ig = Fraction(3, 5), Fraction(4, 5)
    uv = (br, br * ig)
    vu = (br * ig, br)
    n2 = uv[0]**2 + uv[1]**2
    dot = uv[0]*vu[0] + uv[1]*vu[1]
    cr = vu[1]*uv[0] - vu[0]*uv[1]
    print(f"  exact beta=3/5: u(+)v={uv}, |.|^2={n2}, Euclid={2*br*br}, cos={dot/n2}, sin={cr/n2}, tan={cr/dot}")
    for b in (0.60, 0.80, 0.99):
        spd = b * math.sqrt(2.0 - b * b)
        spde = math.sqrt(2.0) * b
        dphi = math.degrees(math.atan(b * b / (2.0 * math.sqrt(1.0 - b * b))))
        print(f"  beta={b:.2f}: |u(+)v|={spd:.6f}c |u+v|_E={spde:.6f}c diff={(spd/spde-1)*100:+.3f}% dphi={dphi:.4f} deg")

    print("=== 2A. S^2 geodesic holonomy (R=6371 km) ===")
    R = 6371.0
    for lbl, L in [("100 km", 100.0), ("1000 km", 1000.0), ("2000 km", 2000.0),
                   ("pi/4 R", math.pi/4*R), ("pi/2 R", math.pi/2*R)]:
        a = L / R
        ca, sa = math.cos(a), math.sin(a)
        d1 = (ca*ca, sa*ca, sa)
        d2 = (ca*ca, sa, sa*ca)
        th = 2.0 * math.asin(min(1.0, math.dist(d1, d2) / 2.0))
        gg = R * th
        if ca > 1e-9:
            pl = (ca*math.cos(a/ca), ca*math.sin(a/ca), sa)
            pg = R * 2.0 * math.asin(min(1.0, math.dist(d1, pl) / 2.0))
            pstr = f"{pg:.3f} km ({pg/L*100:.3f}%)"
        else:
            pstr = "Singular"
        print(f"  {lbl:7s}: alpha={math.degrees(a):.2f} deg geod={gg:.3f} km ({gg/L*100:.3f}%, {math.degrees(th):.3f} deg) lat={pstr}")

    print("=== 2B. SO(3) finite rotations ===")
    for deg in (45, 90):
        th = math.radians(deg)
        m1 = matmul3(rot_y(th), rot_x(th))
        m2 = matmul3(rot_x(th), rot_y(th))
        mrel = matmul3(transpose3(m1), m2)
        tr = mrel[0][0] + mrel[1][1] + mrel[2][2]
        sep = rot_angle_deg(mrel)
        s = 1.0 / math.sqrt(2.0)
        rp = rodrigues((s, s, 0.0), math.sqrt(2.0) * th)
        err = rot_angle_deg(matmul3(transpose3(rp), m1))
        print(f"  theta={deg}: trace={tr:.6f} sep={sep:.4f} deg R_par_err={err:.4f} deg")

    print("=== 3A. Steady quadratic drag ===")
    r90 = 2.0**(-0.25)
    for deg in (0, 90, 120, 150):
        ra = 1.0 / math.sqrt(2.0 * math.cos(math.radians(deg / 2.0)))
        print(f"  angle={deg:3d}: ratio={ra:.6f} ({(ra-1)*100:+.4f}%)")
    s1 = rk4_quad(1.0, 0.0)
    s2 = rk4_quad(0.0, 1.0)
    s12 = rk4_quad(1.0, 1.0)
    rk_r = math.hypot(s12[2], s12[3]) / math.hypot(s1[2] + s2[2], s1[3] + s2[3])
    print(f"  RK4 T=20 ratio={rk_r:.10f} exact={r90:.10f} diff={abs(rk_r - r90):.2e}")
    mp, mt = math.sqrt(7.0), math.sqrt(5.0)
    ap, at = math.degrees(math.atan2(2.0, math.sqrt(3.0))), math.degrees(math.atan2(4.0, 3.0))
    print(f"  unequal (3,0)+(0,4): mag={(mt/mp-1)*100:+.4f}% ang_par={ap:.4f} ang_true={at:.4f} defl={at-ap:+.4f} deg")

    print("=== 3B. Coulomb static-friction cone ===")
    fj2 = 2 * Fraction(4, 5)**2
    fj = math.sqrt(float(fj2))
    print(f"  |F1+F2|^2/Fs^2={fj2} |F1+F2|={fj:.6f} Fs a_eq={fj-1:.6f} a_075={fj-0.75:.6f}")

    print("=== 4. Kernel audit (K2-K5) ===")
    # K3 exact density
    brute_i8 = sum(1 for x in range(-128, 128) for y in range(-128, 128) if is_perf_sq(x*x + y*y))
    fast_i8 = count_int_norm_vectors(-128, 127)
    exact_i16 = count_int_norm_vectors(-32768, 32767)
    tot_i16 = 65536 * 65536
    p1 = exact_i16 / tot_i16
    p2 = p1 * p1
    print(f"  [K3] i8 brute={brute_i8} fast={fast_i8}; i16={exact_i16}/{tot_i16} ({p1*100:.6f}%), pair={p2*100:.8f}% (~1 in {round(1/p2):,})")
    for v in ((2, 2), (32767, 1), (32766, 1)):
        print(f"       non-sq witness {v}: |v|^2={v[0]**2+v[1]**2} is_sq={is_perf_sq(v[0]**2+v[1]**2)}")

    # Full corpus stats
    specs = rebuild_corpus()
    n_total = len(specs)
    n_valid = 0
    n_t_gt1_u_nz = 0
    n_orth_obs_fail = 0
    n_pair_sq = 0
    n_zero_overlap = 0
    zero_overlap_idx = []
    for idx, (vx, vy, wx, wy, ux, uy, t) in enumerate(specs):
        if t <= 0:
            continue
        n_valid += 1
        if t > 1 and (ux != 0 or uy != 0):
            n_t_gt1_u_nz += 1
        dot = vx * wx + vy * wy
        cr = vx * wy - vy * wx
        if dot == 0:
            bx, by = t * (ux + vx), t * (uy + vy)
            cx, cy = t * (ux + wx), t * (uy + wy)
            if bx * cx + by * cy != 0:
                n_orth_obs_fail += 1
        if is_perf_sq(vx*vx + vy*vy) and is_perf_sq(wx*wx + wy*wy):
            n_pair_sq += 1
        if dot == 0 and cr == 0:
            n_zero_overlap += 1
            if len(zero_overlap_idx) < 20:
                zero_overlap_idx.append((idx, (vx, vy, wx, wy, ux, uy, t)))
    print(f"  [Corpus] total={n_total} valid={n_valid}")
    print(f"  [K2] t>1 & u!=0: {n_t_gt1_u_nz}; OrthValid & B.C!=0: {n_orth_obs_fail}")
    print(f"  [K3] corpus pairs with both perfect-square norms: {n_pair_sq}/{n_valid} ({n_pair_sq/n_valid*100:.4f}%)")
    print(f"  [K4] zero-vector Orth&Collinear overlap count={n_zero_overlap}, indices={zero_overlap_idx}")

    # K5 lattice quantization
    for F in (100, 32767):
        wx, wy = round(F * 0.5), round(F * math.sqrt(3.0) / 2.0)
        rq = (F + wx)**2 + wy**2
        re = 3 * F * F
        print(f"  [K5] F={F}: w=({wx},{wy}) res_q={rq:,} exact={re:,} diff={rq-re:+,} ({(rq-re)/re*100:+.6f}%)")
    print(f"  [K5] dot(-32768,-32768,-32768,-32768)={(-32768)**2*2} (i32::MAX+1={2**31}); 20000+20000={40000}>32767")


if __name__ == "__main__":
    main()
