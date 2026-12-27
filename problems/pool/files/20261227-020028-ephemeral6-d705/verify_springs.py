"""Independent re-derivation of the spring-compose boundary numbers.

Does not import the archived program.  Usage:
    python -I verify_springs.py spring_orig.json
The JSON argument is the output of the archived script with --json; every
number it reports that is recomputed here is compared with exact equality.
Methods: (1) nodal finite elements solved exactly over Q, (2) sympy continuum
integrals with a stationarity test, (3) direct piecewise-linear algebra,
(4) a brute-force recount of the floor-series sweep.  Negative controls E1-E6
inject known errors and must change the result.
"""
from fractions import Fraction as Q
import itertools
import json
import sys

import sympy as sp

results = []


def record(name, mine, theirs):
    ok = Q(mine) == Q(theirs) if not isinstance(mine, (list, tuple)) else list(mine) == list(theirs)
    results.append((name, str(mine), str(theirs), ok))
    return ok


def neg(name, wrong, right):
    """Negative control: the injected error must differ from the correct value."""
    detected = Q(wrong) != Q(right)
    results.append(("NEG " + name, str(wrong), "!= " + str(right), detected))


# ---------------------------------------------------------------- FE solver
def solve_tridiagonal(diag, off, rhs):
    n = len(diag)
    c, d = [Q(0)] * n, [Q(0)] * n
    b = diag[:]
    for i in range(n):
        if i:
            m = off[i - 1] / b[i - 1]
            b[i] -= m * off[i - 1]
            rhs = rhs[:]
            rhs[i] -= m * rhs[i - 1]
    x = [Q(0)] * n
    for i in reversed(range(n)):
        x[i] = (rhs[i] - (off[i] * x[i + 1] if i < n - 1 else 0)) / b[i]
    return x


def fe_stack(springs, load, n_el, lumping="consistent"):
    """Vertical stack top->bottom, top node fixed, downward displacement positive.

    springs: list of (k, W).  Each spring -> n_el elements of stiffness n_el*k.
    Returns nodal displacements (including the fixed top node) and element data.
    """
    elems = []
    for k, w in springs:
        for _ in range(n_el):
            elems.append((Q(k) * n_el, Q(w) / n_el))
    m = len(elems)  # free nodes 1..m
    diag = [Q(0)] * m
    off = [Q(0)] * (m - 1)
    f = [Q(0)] * m
    for e, (ke, we) in enumerate(elems):
        a, b = e, e + 1  # node indices, node 0 fixed
        if a >= 1:
            diag[a - 1] += ke
            off[a - 1] -= ke
        diag[b - 1] += ke
        if lumping == "consistent":
            if a >= 1:
                f[a - 1] += we / 2
            f[b - 1] += we / 2
        elif lumping == "lower":  # E4: wrong lumping
            f[b - 1] += we
    f[m - 1] += Q(load)
    u = [Q(0)] + solve_tridiagonal(diag, off, f)
    return u, elems


def fe_spring_extensions(springs, load, n_el, lumping="consistent"):
    u, _ = fe_stack(springs, load, n_el, lumping)
    out, idx = [], 0
    for _ in springs:
        out.append(u[idx + n_el] - u[idx])
        idx += n_el
    return out, u[-1]


# ---------------------------------------------------------- continuum (sympy)
xi, eps = sp.symbols("xi eps")


def continuum_stack(springs, load, perturb=None):
    """Exact continuum fields.  xi in [0,1] is material coordinate from top of each spring.

    Tension in spring j at xi: T = load + (weights of springs below) + W_j (1 - xi).
    Returns elastic, spring gravity potential, load potential, bottom displacement.
    perturb: optional list of sympy expressions phi_j(xi) added (times eps) to
    the displacement field; phi must keep continuity, phi_0(0)=0.
    """
    springs = [(sp.Rational(str(k)), sp.Rational(str(w))) for k, w in springs]
    load = sp.Rational(str(load))
    elastic = grav = 0
    u_top = 0
    for j, (k, w) in enumerate(springs):
        below = sum(ww for _, ww in springs[j + 1:])
        tension = load + below + w * (1 - xi)
        u0 = u_top + sp.integrate(tension / k, (xi, 0, xi))
        u = u0 + (eps * perturb[j] if perturb is not None else 0)
        strain = sp.diff(u, xi)
        elastic += sp.integrate(k * strain**2 / 2, (xi, 0, 1))
        grav += -sp.integrate(w * u, (xi, 0, 1))
        u_top = u0.subs(xi, 1)  # unperturbed; phi_j already holds the total perturbation
        u_end = u.subs(xi, 1)
    load_pot = -load * u_end
    return sp.simplify(elastic), sp.simplify(grav), sp.simplify(load_pot), sp.simplify(u_top)


def q(expr):
    expr = sp.nsimplify(expr)
    return Q(int(sp.numer(expr)), int(sp.denom(expr)))


def main(path):
    rep = json.load(open(path, encoding="utf-8"))
    k1, k2, F = 120, 360, 9

    # ---------------- [0] ideal benchmark and positive control W = 0
    for n_el in (1, 2, 3, 7, 16):
        ext, total = fe_spring_extensions([(k1, 0), (k2, 0)], F, n_el)
        record(f"W=0 FE N={n_el} total ext", total, Q(1, 10))
    e, g, lp, ub = continuum_stack([(k1, 0), (k2, 0)], F)
    record("W=0 continuum elastic energy", q(e), Q(9, 20))
    b = rep["benchmark"]
    record("benchmark x_s", Q(F, 120) + Q(F, 360), Q(b["series"]["x_s_m"]))
    record("benchmark k_s", 1 / (Q(1, 120) + Q(1, 360)), Q(b["series"]["k_s_n_per_m"]))
    record("benchmark E", Q(F * F, 2) * (Q(1, 120) + Q(1, 360)), Q(b["series"]["e_total_j"]))
    record("parallel x", Q(F, 480), Q(b["parallel_equal_extension"]["x_p_m"]))
    record("ratio series/add", (Q(F, 120) + Q(F, 360)) / Q(F, 480), Q(b["wrong_stiffness_sum"]["ratio_x_s_over_x_add"]))
    neg("E3 series by k1+k2", Q(F, k1 + k2), Q(1, 10))

    # ---------------- [a] heavy springs
    sw = rep["self_weight"]
    ew = sw["equal_weight_counterexample"]
    order12 = [(k1, 6), (k2, 6)]
    order21 = [(k2, 6), (k1, 6)]
    fe = {}
    for name, stack in (("12", order12), ("21", order21)):
        for load in (0, F):
            vals = {fe_spring_extensions(stack, load, n)[1] for n in (1, 2, 3, 7, 16)}
            record(f"FE N-independence order {name} F={load}", len(vals), 1)
            fe[(name, load)] = vals.pop()
    record("dL 1->2 (FE)", fe[("12", F)], Q(ew["order_1_over_2_dl_m"]["exact"]))
    record("dL 2->1 (FE)", fe[("21", F)], Q(ew["order_2_over_1_dl_m"]["exact"]))
    record("unloaded 1->2", fe[("12", 0)], Q(ew["order_1_over_2_unloaded_m"]))
    record("unloaded 2->1", fe[("21", 0)], Q(ew["order_2_over_1_unloaded_m"]))
    record("order diff", fe[("12", F)] - fe[("21", F)], Q(ew["order_diff_12_minus_21_m"]["exact"]))
    record("F/dL 1->2", F / fe[("12", F)], Q(ew["order_1_over_2_load_over_total_extension_n_per_m"]["exact"]))
    record("F/dL 2->1", F / fe[("21", F)], Q(ew["order_2_over_1_load_over_total_extension_n_per_m"]["exact"]))
    record("equilibrium secant", F / (fe[("12", F)] - fe[("12", 0)]), Q(ew["equilibrium_secant_0_to_9n_n_per_m"]))
    # order difference independent of F, and its closed form (k2 W2 - k1 W1)/(k1 k2)
    diffs = {fe_spring_extensions(order12, f, 2)[1] - fe_spring_extensions(order21, f, 2)[1] for f in (0, 1, 3, 9, Q(25, 2), 100)}
    record("order diff independent of F", len(diffs), 1)
    # E1: whole weight at the lower end of each spring
    wrong1 = (F + 6 + 6) / Q(k1) + (F + 6) / Q(k2)
    neg("E1 weight lumped at lower end", wrong1, fe[("12", F)])
    # E2: upper spring ignores weight of lower spring
    wrong2 = (F + 3) / Q(k1) + (F + 3) / Q(k2)
    neg("E2 upper tension omits lower weight", wrong2, fe[("12", F)])
    # E4: FE with all element weight on the lower node
    wrong4 = fe_spring_extensions(order12, F, 2, lumping="lower")[1]
    neg("E4 FE lower-node lumping N=2", wrong4, fe[("12", F)])

    # continuum energies
    for name, stack, key in (("12", order12, "order_1_over_2_energy"), ("21", order21, "order_2_over_1_energy")):
        e, g, lp, ub = continuum_stack(stack, F)
        en = ew[key]
        record(f"continuum bottom disp {name}", q(ub), fe[(name, F)])
        record(f"elastic {name}", q(e), Q(en["elastic_j"]))
        record(f"spring gravity {name}", q(g), Q(en["spring_gravity_j"]))
        record(f"load potential {name}", q(lp), Q(en["load_potential_j"]))
        record(f"total potential {name}", q(e + g + lp), Q(en["total_potential_j"]))
        e0, g0, _, _ = continuum_stack(stack, 0)
        record(f"elastic change 0->9 {name}", q(e - e0), Q(en["elastic_change_j"]))
        record(f"work 0->9 {name}", q(e - e0 + g - g0), Q(en["work_0_to_9n_j"]))
        record(f"work equals int F dx (1/90) {name}", q(e - e0 + g - g0), Q(81, 180))
        # stationarity of the potential under polynomial perturbations
        phis = [[xi, 0 * xi + 1], [xi**2, 1 + xi * (1 - xi)], [xi * (1 - xi), xi**3 * 0 + 0]]
        for phi in phis:
            ep, gp, lpp, _ = continuum_stack(stack, F, perturb=phi)
            dpi = sp.diff(ep + gp + lpp, eps).subs(eps, 0)
            record(f"stationarity {name} phi={phi}", q(sp.simplify(dpi)), 0)
        # E5: uniform-strain field with the same end displacement is not stationary
        (ka, wa), (kb, wb) = stack
        xa, xb = (F + wb + Q(wa, 2)) / ka, (F + Q(wb, 2)) / kb
        uni = continuum_uniform(stack, F, xa, xb)
        neg(f"E5 uniform-strain energy {name}", uni, q(e + g + lp))
    e12, *_ = continuum_stack(order12, F)
    e21, *_ = continuum_stack(order21, F)
    record("elastic diff 12-21", q(e12 - e21), Q(ew["elastic_diff_12_minus_21_j"]))
    lumped = Q(18**2, 2 * k1) + Q(12**2, 2 * k2)
    record("energy omitted by lumping", q(e12) - lumped, Q(ew["elastic_energy_omitted_by_lumping_j"]))

    # control k1 W1 = k2 W2
    cc = sw["commutativity_restored_control"]
    a = fe_spring_extensions([(k1, 9), (k2, 3)], F, 3)[1]
    bb = fe_spring_extensions([(k2, 3), (k1, 9)], F, 3)[1]
    record("control dL 1->2", a, Q(cc["order_1_over_2_dl_m"]["exact"]))
    record("control dL 2->1", bb, Q(cc["order_2_over_1_dl_m"]["exact"]))
    record("control unloaded", fe_spring_extensions([(k1, 9), (k2, 3)], 0, 3)[1], Q(cc["unloaded_m"]))

    # parallel heavy springs, common guided end, equal free length.
    par = sw["parallel_heavy_springs"]
    for load, kx, kt1, kt2 in ((0, "unloaded_x_m", "unloaded_t1_n", "unloaded_t2_n"), (F, "at_9n_x_m", "at_9n_t1_n", "at_9n_t2_n")):
        # FE: each spring alone with an unknown bottom force t_i; bottom displacement
        # u_i(t) is affine in t; solve u_1(t1) = u_2(t2), t1 + t2 = load.
        u1a, u1b = fe_spring_extensions([(k1, 6)], 0, 4)[1], fe_spring_extensions([(k1, 6)], 1, 4)[1]
        u2a, u2b = fe_spring_extensions([(k2, 6)], 0, 4)[1], fe_spring_extensions([(k2, 6)], 1, 4)[1]
        s1, s2 = u1b - u1a, u2b - u2a
        t1 = (u2a - u1a + s2 * load) / (s1 + s2)
        t2 = load - t1
        x = u1a + s1 * t1
        record(f"parallel x F={load}", x, Q(par[kx]))
        record(f"parallel t1 F={load}", t1, Q(par[kt1]))
        record(f"parallel t2 F={load}", t2, Q(par[kt2]))
    # load at which spring 1 bottom tension reaches zero: t1 = 0
    zero_load = next(L for L in (Q(n, 4) for n in range(0, 400)) if (lambda L: (u2a - u1a + s2 * L) / (s1 + s2))(L) == 0)
    record("spring1 zero-tension load", zero_load, Q(par["spring1_zero_tension_load_n"]))

    # ---------------- [b] piecewise
    pw = rep["piecewise_nonlinearity"]
    pre = pw["series_preload"]["regimes"]

    def preload_x(f, k, f0):
        return max(Q(0), Q(f) - f0) / k

    def preload_total(f):
        return preload_x(f, 120, 3) + preload_x(f, 360, 6)

    def energy_closed_ref(f):
        tot = Q(0)
        for k, f0 in ((120, Q(3)), (360, Q(6))):
            x = preload_x(f, k, f0)
            tot += f0 * x + Q(k) * x * x / 2  # integral of (f0 + k s) ds over the opening
        return tot

    def work_integral(xfun, f_end, steps=3600):
        # exact trapezoid on a fine uniform grid in F: exact because x(F) is piecewise linear
        # with knots at multiples of f_end/steps (3, 6, 18 are on the grid here).
        w = Q(0)
        prev_f, prev_x = Q(0), xfun(Q(0))
        for i in range(1, steps + 1):
            f = Q(f_end) * i / steps
            x = xfun(f)
            w += (prev_f + f) * (x - prev_x) / 2
            prev_f, prev_x = f, x
        return w

    record("preload x(5)", preload_total(5), Q(pre["3_to_6_n"]["x_at_5n_m"]["exact"]))
    record("preload x(9)", preload_total(9), Q(pre["above_6_n"]["x_at_9n_m"]["exact"]))
    record("preload U(9)", energy_closed_ref(9), Q(pre["above_6_n"]["e_total_at_9n_j"]))
    record("preload work 0->9", work_integral(preload_total, 9), Q(pre["above_6_n"]["work_integral_0_to_9n_j"]))
    record("preload U*(9)", 9 * preload_total(9) - energy_closed_ref(9), Q(pre["above_6_n"]["complementary_energy_at_9n_j"]))
    record("preload U(5)", energy_closed_ref(5), Q(pre["3_to_6_n"]["energy_at_5n_j"]))
    record("preload U*(5)", 5 * preload_total(5) - energy_closed_ref(5), Q(pre["3_to_6_n"]["complementary_energy_at_5n_j"]))
    record("preload tangent above 6", 1 / (preload_total(10) - preload_total(9)), 90)

    bot = pw["series_bottoming"]

    def bot_x(f):
        return min(Q(f) / 120, Q(1, 40)) + min(Q(f) / 360, Q(1, 20))

    def bot_energy(f):
        x1, x2 = min(Q(f) / 120, Q(1, 40)), min(Q(f) / 360, Q(1, 20))
        return 60 * x1 * x1 + 180 * x2 * x2

    record("bottoming x(3)", bot_x(3), Q(bot["x_at_3n_m"]))
    record("bottoming x(9)", bot_x(9), Q(bot["x_at_9n_m"]["exact"]))
    record("bottoming U(9)", bot_energy(9), Q(bot["e_total_at_9n_j"]))
    record("bottoming work 0->9", work_integral(bot_x, 9), Q(bot["work_integral_0_to_9n_j"]))
    record("bottoming U*(9)", 9 * bot_x(9) - bot_energy(9), Q(bot["complementary_energy_at_9n_j"]))
    record("bottoming locked energy", bot_energy(18), Q(bot["locked_energy_j"]))
    record("bottoming U*(18)", 18 * bot_x(18) - bot_energy(18), Q(bot["complementary_energy_at_18n_j"]))
    record("bottoming U*(21)", 21 * bot_x(21) - bot_energy(21), Q(bot["complementary_energy_at_21n_j"]))

    gap = pw["parallel_unequal_free_lengths"]
    d = Q(1, 100)

    def gap_force(x):
        return 120 * x + 360 * max(Q(0), x - d)

    # invert by bisection on exact rationals is unnecessary: force is piecewise linear
    x9 = (9 + 360 * d) / 480 if gap_force(d) < 9 else Q(9, 120)
    record("gap engagement force", gap_force(d), Q(gap["engagement_force_n"]))
    record("gap x(9)", x9, Q(gap["x_at_9n_m"]["exact"]))
    record("gap check force at x(9)", gap_force(x9), 9)
    record("gap f1(9)", 120 * x9, Q(gap["f1_at_9n_n"]))
    record("gap f2(9)", 360 * (x9 - d), Q(gap["f2_at_9n_n"]))
    ug = 60 * x9 * x9 + 180 * (x9 - d) ** 2
    record("gap U(9)", ug, Q(gap["e_total_at_9n_j"]))
    record("gap U*(9)", 9 * x9 - ug, Q(gap["complementary_energy_at_9n_j"]))

    def gap_x(f):
        f = Q(f)
        return f / 120 if f <= Q(6, 5) else (f + 360 * d) / 480

    record("gap work 0->9", work_integral(gap_x, 9, steps=7500), Q(gap["work_integral_0_to_9n_j"]))

    # ---------------- [c] quantization
    qz = rep["quantization"]
    fc = qz["issue_19_floor_compliance"]
    record("floor compliance x(9) mm", 9 * (1000 // 120 + 1000 // 360), fc["predicted_x_at_9n_mm"])
    record("floor sum once x(9) mm", 9 * ((Q(1000, 120) + Q(1000, 360)).__floor__()), fc["floor_sum_once_x_at_9n_mm"])

    def fl(a, b):
        return (a * b) // (a + b)

    def sweep(op):
        bad = pos = zero = 0
        first = firstpos = None
        for a, b, c in itertools.product(range(1, 31), repeat=3):
            ab, bc = op(a, b), op(b, c)
            zero += (ab == 0 or bc == 0)
            l = op(ab, c) if ab + c else 0
            r = op(a, bc) if a + bc else 0
            if l != r:
                bad += 1
                first = first or [a, b, c]
                if l > 0 and r > 0:
                    pos += 1
                    firstpos = firstpos or [a, b, c]
        return bad, pos, zero, first, firstpos

    bad, pos, zero, first, firstpos = sweep(fl)
    swp = qz["floor_series_associativity_sweep"]
    record("sweep non-associative", bad, swp["non_associative_triples"])
    record("sweep both positive", pos, swp["positive_outputs_non_associative_triples"])
    record("sweep zero intermediate", zero, swp["zero_intermediate_triples"])
    record("sweep first witness", first, swp["first_lex_witness"]["triple"])
    record("sweep first positive witness", firstpos, swp["first_positive_outputs_witness"]["triple"])

    # docstring claim: for positive a, b, floor(ab/(a+b)) == 0 iff min(a, b) == 1 (checked 1..200)
    crit = all((fl(a, b) == 0) == (min(a, b) == 1) for a in range(1, 201) for b in range(1, 201))
    record("zero criterion min(a,b)=1 on [1..200]^2", int(crit), 1)
    # one-unit bound between nested floors and a single final floor
    onebound = all(0 <= (a * b * c) // (a * b + b * c + c * a) - fl(fl(a, b), c) <= 1
                   and 0 <= (a * b * c) // (a * b + b * c + c * a) - fl(a, fl(b, c)) <= 1
                   for a, b, c in itertools.product(range(1, 31), repeat=3))
    record("one-unit bound on [1..30]^3", int(onebound), 1)

    def rnd(a, b):  # E6: round-half-up instead of floor
        return (2 * a * b + (a + b)) // (2 * (a + b))

    neg("E6 rounding instead of floor (count)", sweep(rnd)[0], bad)


    # ---------------- claims stated only in the record text (legacy-a3ac7fb28f0f draft.artifact)
    for name, stack, ex_x, ex_e0, ex_de, ex_dg in (("12", order12, (Q(3, 20), Q(1, 30)), Q(11, 30), Q(6, 5), Q(-3, 4)),
                                                   ("21", order21, (Q(1, 20), Q(1, 10)), Q(1, 6), Q(9, 10), Q(-9, 20))):
        ext, _ = fe_spring_extensions(stack, F, 5)
        record(f"text (x_a, x_b) {name}", list(ext), list(ex_x))
        e9, g9, _, _ = continuum_stack(stack, F)
        e0, g0, _, _ = continuum_stack(stack, 0)
        record(f"text initial elastic {name}", q(e0), ex_e0)
        record(f"text elastic increase {name}", q(e9 - e0), ex_de)
        record(f"text spring gravity change {name}", q(g9 - g0), ex_dg)
    # single-spring formulas E = kx^2/2 + W^2/(24k), G = -Wx/2 - W^2/(12k) at prescribed x
    kk, ww, xx, uu = sp.symbols("k W x u", positive=True)
    e_u = xx + ww / kk * (uu - sp.Rational(1, 2))
    E_ = sp.integrate(kk * e_u**2 / 2, (uu, 0, 1))
    disp = sp.integrate(e_u.subs(uu, sp.Symbol("v")), (sp.Symbol("v"), uu, 1))
    G_ = -sp.integrate(ww * disp, (uu, 0, 1))
    record("text E formula", int(sp.simplify(E_ - (kk * xx**2 / 2 + ww**2 / (24 * kk))) == 0), 1)
    record("text G formula", int(sp.simplify(G_ - (-ww * xx / 2 - ww**2 / (12 * kk))) == 0), 1)
    record("text E12-E21 = W(F+W)(1/k1-1/k2)", q(e12 - e21), Q(6 * 15) * (Q(1, 120) - Q(1, 360)))
    record("text control F/X", Q(F) / fe_spring_extensions([(k1, 9), (k2, 3)], F, 2)[1], 54)
    # Riemann sums with N = 16 for upper spring in order 1->2 (tension at bottom F+W2 = 15 N)
    def riem(off):
        n = 16
        return sum((15 + (i + off) * Q(6, n)) / (120 * n) for i in range(n))
    record("text N=16 left sum", riem(Q(0)), Q(19, 128))
    record("text N=16 midpoint sum", riem(Q(1, 2)), Q(3, 20))
    record("text N=16 right sum", riem(Q(1)), Q(97, 640))
    record("text Fx preload", 9 * preload_total(9), Q(21, 40))
    record("text Fx gap", 9 * x9, Q(189, 800))
    record("text bottoming wrong alt (9-3)/360 total", Q(1, 40) + Q(6, 360), Q(1, 24))
    # U* = integral of x dF (independent of F x - U)
    def int_x_df(xfun, f_end, steps=3600):
        tot = Q(0)
        for i in range(steps):
            a_, b_ = Q(f_end) * i / steps, Q(f_end) * (i + 1) / steps
            tot += (xfun(a_) + xfun(b_)) * (b_ - a_) / 2
        return tot
    record("text U* preload = int x dF", int_x_df(preload_total, 9), Q(13, 80))
    record("text U* bottoming = int x dF", int_x_df(bot_x, 9), Q(3, 10))
    record("text U* gap = int x dF", int_x_df(gap_x, 9, steps=7500), Q(1179, 8000))
    record("text U*(21) bottoming = int x dF", int_x_df(bot_x, 21, steps=4200), Q(87, 80))
    # one-unit bound h(t,c)-h(floor t,c) < 1 for rational t, c > 0 (random exact sample)
    import random
    rng = random.Random(1)
    worst = Q(0)
    for _ in range(20000):
        t = Q(rng.randint(1, 10**6), rng.randint(1, 10**3)); c = Q(rng.randint(1, 10**6), rng.randint(1, 10**3))
        m_ = Q(t.__floor__())
        if m_ == 0:
            continue
        gap_ = t * c / (t + c) - m_ * c / (m_ + c)
        worst = max(worst, gap_)
    record("text h(t,c)-h(floor t,c) < 1 (20000 samples)", int(worst < 1), 1)

    ok = all(r[3] for r in results)
    for r in results:
        print(("OK  " if r[3] else "FAIL"), r[0], "|", r[1], "|", r[2])
    print("checks", len(results), "all_ok", ok)
    return 0 if ok else 1


def continuum_uniform(stack, load, xa, xb):
    """Potential when each spring stretches uniformly with the true end extensions (E5)."""
    (ka, wa), (kb, wb) = stack
    xa, xb = Q(xa), Q(xb)
    elastic = Q(ka) * xa * xa / 2 + Q(kb) * xb * xb / 2
    # displacement of material at xi from top: upper xa*xi, lower xa + xb*xi; mean values
    grav = -Q(wa) * xa / 2 - Q(wb) * (xa + xb / 2)
    return elastic + grav - Q(load) * (xa + xb)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
