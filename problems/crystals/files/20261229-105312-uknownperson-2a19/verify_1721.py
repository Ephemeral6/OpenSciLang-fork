"""Independent verification of crystals/20261226-130252-gavinnull-1721
(two-point dual ceiling L <= -8.941643688036 for 3D Lennard-Jones).
Reads dual-R6.json strictly as data; does NOT run any author scripts.
Single-threaded, low RAM, zero local paths.
"""
from fractions import Fraction
import json
import math
import sys
import mpmath as mp


def ceil_decimal(frac: Fraction, ndigits: int) -> str:
    """Exact rigorous upward rounding of a Fraction to ndigits decimal places."""
    scale = 10**ndigits
    # ceil(frac * scale)
    num = frac.numerator * scale
    den = frac.denominator
    q = -((-num) // den)
    sign = "-" if q < 0 else ""
    aq = abs(q)
    return f"{sign}{aq // scale}.{aq % scale:0{ndigits}d}"


def load_data(path):
    d = json.loads(open(path, "r", encoding="utf-8").read())
    den = int(d["common_denominator"])
    R = Fraction(int(d["R"]), 1)
    D = Fraction(int(d["D_numerator"]), den)
    rs = [Fraction(int(x), den) for x in d["shell_radius_numerators"]]
    ws = [Fraction(int(x), den) for x in d["shell_weight_numerators"]]
    assert len(rs) == len(ws)
    assert all(w >= 0 and Fraction(0) < r <= R for r, w in zip(rs, ws))
    assert D >= 0
    return R, D, rs, ws


def exact_moments_and_bounds(R, D, rs, ws):
    def A_n(n):
        return sum((w * (r ** (-n)) for r, w in zip(rs, ws)), Fraction(0)) + D * (R ** (3 - n)) / (n - 3)

    A6 = A_n(6)
    A12 = A_n(12)
    G0 = sum(ws, Fraction(0)) - D * (R**3) / 3

    # Projection density on [0, R]: g(u) = sum_{r_i >= u} w_i/(2*r_i) - D*(R^2 - u^2)/4
    pts = sorted(set([Fraction(0), R] + list(rs)))
    # Check 2 * int_0^R g(u) du == G(0) exactly
    int_2g = Fraction(0)
    m2_proj = Fraction(0)
    for a, b in zip(pts[:-1], pts[1:]):
        mid = (a + b) / 2
        S_w = sum((w / (2 * r) for r, w in zip(rs, ws) if r >= mid), Fraction(0))
        # int_a^b (S_w - D*R^2/4 + D*u^2/4) du
        c0 = S_w - D * (R**2) / 4
        c2 = D / 4
        int_2g += 2 * (c0 * (b - a) + c2 * (b**3 - a**3) / 3)
        # On [a, b], g'(u) = D*u/2 >= 0, so |g(u)| <= max(|g(a+)|, |g(b-)|)
        ga = c0 + c2 * a * a
        gb = c0 + c2 * b * b
        M_seg = max(abs(ga), abs(gb))
        m2_proj += 2 * M_seg * (b**3 - a**3) / 3
    assert int_2g == G0, f"Projection check failed: {int_2g} != {G0}"
    crude_m2 = sum((w * r * r for r, w in zip(rs, ws)), Fraction(0)) / 3 + D * (R**5) / 15
    return A6, A12, G0, m2_proj, crude_m2, pts


def tail_cutoff(lam, R, D, rs, ws):
    s_wr = sum((w / r for r, w in zip(rs, ws)), Fraction(0))
    # Find smallest integer K >= 1 such that 1 - lam * (s_wr/K + D*(1 + K*R)/K^3) > 0
    K = 1
    while True:
        term = s_wr / K + D * (1 + K * R) / (K**3)
        margin = Fraction(1) - lam * term
        if margin > 0:
            return K, margin
        K += 1


def make_iv_evaluator(lam, R, D, rs, ws, dps=110):
    mp.iv.dps = dps

    def frac_to_iv(q: Fraction):
        return mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator)

    lam_iv = frac_to_iv(lam)
    R_iv = frac_to_iv(R)
    D_iv = frac_to_iv(D)
    G0_iv = frac_to_iv(sum(ws, Fraction(0)) - D * (R**3) / 3)
    rs_iv = [frac_to_iv(r) for r in rs]
    ws_iv = [frac_to_iv(w) for w in ws]
    wr_iv = [w / r for w, r in zip(ws_iv, rs_iv)]

    def eval_F_iv(k_frac: Fraction):
        if k_frac == 0:
            return mp.iv.mpf(1) + lam_iv * G0_iv
        k = frac_to_iv(k_frac)
        # sum w_i * sin(k*r_i)/(k*r_i) - D*(sin(kR) - kR*cos(kR))/k^3
        s = mp.iv.mpf(0)
        for wr, r in zip(wr_iv, rs_iv):
            s += wr * mp.iv.sin(k * r)
        s = s / k
        kR = k * R_iv
        ball = D_iv * (mp.iv.sin(kR) - kR * mp.iv.cos(kR)) / (k**3)
        return mp.iv.mpf(1) + lam_iv * (s - ball)

    return eval_F_iv


def certify_cover(lam, R, D, rs, ws, m2_bound: Fraction, K: int, max_cells=60000):
    eval_F = make_iv_evaluator(lam, R, D, rs, ws, dps=120)
    # Upper bound on |F''| = lam * |G''| <= lam * m2_bound (round up to Fraction safely)
    M2 = lam * m2_bound
    cache = {}

    def F_lo(k: Fraction):
        if k not in cache:
            iv = eval_F(k)
            cache[k] = iv
        return cache[k].a

    def F_hi(k: Fraction):
        if k not in cache:
            iv = eval_F(k)
            cache[k] = iv
        return cache[k].b

    # Check endpoints [0, K] with recursive/stack DFS using dyadic midpoints
    mp.iv.dps = 120
    M2_iv_hi = (mp.iv.mpf(M2.numerator) / mp.iv.mpf(M2.denominator)).b
    # Quick initial partition into width 1 cells to keep stack shallow
    stack = [(Fraction(i, 1), Fraction(i + 1, 1), 0) for i in range(K - 1, -1, -1)]
    cells = 0
    max_depth = 0
    min_node_lo = None
    min_node_k = None
    while stack:
        a, b, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        cells += 1
        if cells > max_cells:
            return False, f"exceeded max_cells={max_cells}", cells, len(cache), max_depth, min_node_k, min_node_lo
        fa = F_lo(a)
        fb = F_lo(b)
        if F_hi(a) < 0:
            return False, f"NEGATED at k={a} ({float(a):.10f}): F_hi={mp.nstr(F_hi(a), 6)}", cells, len(cache), max_depth, a, F_hi(a)
        if F_hi(b) < 0:
            return False, f"NEGATED at k={b} ({float(b):.10f}): F_hi={mp.nstr(F_hi(b), 6)}", cells, len(cache), max_depth, b, F_hi(b)
        # Update smallest node lower bound
        for kk, vv in [(a, fa), (b, fb)]:
            if min_node_lo is None or vv < min_node_lo:
                min_node_lo = vv
                min_node_k = kk
        h = b - a
        # Linear interpolation remainder <= M2 * h^2 / 8 (rigorous upward rounding via iv)
        h_iv = mp.iv.mpf(h.numerator) / mp.iv.mpf(h.denominator)
        pen_hi = (M2_iv_hi * h_iv * h_iv / 8).b
        if (fa if fa < fb else fb) > pen_hi:
            continue
        if depth >= 22:
            return False, f"max depth hit on [{float(a):.10f}, {float(b):.10f}]", cells, len(cache), max_depth, min_node_k, min_node_lo
        mid = (a + b) / 2
        stack.append((mid, b, depth + 1))
        stack.append((a, mid, depth + 1))
    return True, "COVERED", cells, len(cache), max_depth, min_node_k, min_node_lo


def run_check(label, lam, R, D, rs, ws):
    A6, A12, G0, m2_proj, crude_m2, _ = exact_moments_and_bounds(R, D, rs, ws)
    K, tail_margin = tail_cutoff(lam, R, D, rs, ws)
    ok, msg, cells, nodes, maxd, min_k, min_lo = certify_cover(lam, R, D, rs, ws, m2_proj, K)
    print(f"\n[{label}] lam={lam} -> {msg}")
    if ok:
        ub_unscaled = lam * (A12 - 2 * A6) / 2
        ub_scaled = -lam * (A6 * A6) / (2 * A12)
        print(f"  G(0)={float(G0):.12f}, F(0)={float(1 + lam*G0):.9f}, |G''|<={float(m2_proj):.6f} (crude {float(crude_m2):.3f})")
        print(f"  A6={float(A6):.15f}, A12={float(A12):.15f}, c={(float(A12/A6))**(1/6):.12f}")
        print(f"  bound unscaled={ceil_decimal(ub_unscaled, 12)}, scaled={ceil_decimal(ub_scaled, 12)}")
        print(f"  tail K={K}, F>={float(tail_margin):.6f}; cells={cells}, nodes={nodes}, max_depth={maxd}")
        print(f"  smallest node lower bound F>={mp.nstr(min_lo, 4)} at k={float(min_k):.10f}")
    else:
        print(f"  cells={cells}, nodes={nodes}, max_depth={maxd}")


def aux_checks(R, D, rs, ws):
    print("\n=== Auxiliary non-rigorous checks (k*, lam*, projection quadrature) ===")
    mp.mp.dps = 50
    Rf = mp.mpf(R.numerator) / R.denominator
    Df = mp.mpf(D.numerator) / D.denominator
    rsf = [mp.mpf(r.numerator) / r.denominator for r in rs]
    wsf = [mp.mpf(w.numerator) / w.denominator for w in ws]

    def G_closed(k):
        s = sum(w * mp.sin(k * r) / (k * r) for w, r in zip(wsf, rsf))
        kR = k * Rf
        ball = Df * (mp.sin(kR) - kR * mp.cos(kR)) / (k**3)
        return s - ball

    def G_proj(k):
        pts = sorted(set([Fraction(0), R] + list(rs)))
        total = mp.mpf(0)
        for a, b in zip(pts[:-1], pts[1:]):
            mid = (a + b) / 2
            c0 = sum((w / (2 * r) for r, w in zip(rs, ws) if r >= mid), Fraction(0)) - D * (R**2) / 4
            c0f = mp.mpf(c0.numerator) / c0.denominator
            af = mp.mpf(a.numerator) / a.denominator
            bf = mp.mpf(b.numerator) / b.denominator
            # Exact antiderivative of (c0 + D/4 * u^2) * cos(k*u) on [a, b]
            def F_anti(u):
                return (c0f + Df * u * u / 4) * mp.sin(k * u) / k + Df * u * mp.cos(k * u) / (2 * k * k) - Df * mp.sin(k * u) / (2 * k**3)
            total += 2 * (F_anti(bf) - F_anti(af))
        return total

    # Refine minimum near k=59.009131 using golden-section / secant on G_closed
    k_lo, k_hi = mp.mpf("59.00910"), mp.mpf("59.00916")
    phi = (mp.sqrt(5) - 1) / 2
    for _ in range(80):
        k1 = k_hi - phi * (k_hi - k_lo)
        k2 = k_lo + phi * (k_hi - k_lo)
        if G_closed(k1) < G_closed(k2):
            k_hi = k2
        else:
            k_lo = k1
    k_star = (k_lo + k_hi) / 2
    G_star = G_closed(k_star)
    lam_star = -1 / G_star
    print(f"k*   = {mp.nstr(k_star, 13)}")
    print(f"G*   = {mp.nstr(G_star, 13)}")
    print(f"lam* = {mp.nstr(lam_star, 12)}")
    for kv in [mp.mpf("0.7"), mp.mpf("13.25"), k_star]:
        gc = G_closed(kv)
        gp = G_proj(kv)
        print(f"k={mp.nstr(kv, 8)}: closed={mp.nstr(gc, 20)}, proj={mp.nstr(gp, 20)}, |diff|={mp.nstr(abs(gc-gp), 3)}")

    # Extra subtractions cited in target
    A6, A12, _, _, _, _ = exact_moments_and_bounds(R, D, rs, ws)
    c = (float(A12 / A6)) ** (1.0 / 6.0)
    print(f"c * min(r_i) = {c * float(min(rs)):.6f}")
    print(f"-8.611070 - (-8.941643688036) = {-8.611070 - (-8.941643688036):.6f}")
    print(f"-8.941643688036 - (-9.131675567) = {-8.941643688036 - (-9.131675567):.6f}")


def main():
    R, D, rs, ws = load_data(sys.argv[1])
    print(f"Loaded dual-R6.json: R={R}, shells={len(rs)}")
    # Main rigorous checks
    run_check("main lam=998646/1000000", Fraction(998646, 1000000), R, D, rs, ws)
    run_check("GPT  lam=1000/1002", Fraction(1000, 1002), R, D, rs, ws)
    # 4 negative controls
    run_check("NEG1 lam=998647/1000000", Fraction(998647, 1000000), R, D, rs, ws)
    run_check("NEG2 weights*1.001", Fraction(998646, 1000000), R, D, rs, [w * Fraction(1001, 1000) for w in ws])
    run_check("NEG3 D*0.999", Fraction(998646, 1000000), R, D * Fraction(999, 1000), rs, ws)
    run_check("NEG4 D*1.001", Fraction(998646, 1000000), R, D * Fraction(1001, 1000), rs, ws)
    aux_checks(R, D, rs, ws)


if __name__ == "__main__":
    main()
