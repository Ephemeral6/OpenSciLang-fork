"""Independent recheck of verify-5-rotation-limit (Annila & Wikstrom 2022, Front. Phys. 10:995977, Eq. 24).

Usage: python -I check_rot.py [ARTICLE.pdf]
The optional PDF (https://www.frontiersin.org/articles/10.3389/fphy.2022.995977/pdf) is only used to
print the transcribed passage around Eq. (24); needs PyMuPDF for that. Algebra needs sympy.
"""
import re
import sys

import sympy as sp

sys.stdout.reconfigure(encoding="utf-8")

r, mu, a, k, x = sp.symbols("r mu a k x", positive=True)
v2 = sp.Symbol("v2", positive=True)


def solve_v2(acc_bg):
    """Eq. (24): v^2/r = a_bg + mu/r^2, solved for v^2."""
    sol = sp.solve(sp.Eq(v2 / r, acc_bg + mu / r**2), v2)
    assert len(sol) == 1
    return sp.simplify(sol[0])


def main():
    ok = True
    V2 = solve_v2(a)
    print("(a) v^2 =", V2, "| expected a*r + mu/r:", sp.simplify(V2 - (a * r + mu / r)) == 0)
    ok &= sp.simplify(V2 - (a * r + mu / r)) == 0

    lim_ratio = sp.limit(sp.sqrt(V2) / sp.sqrt(a * r), r, sp.oo)
    lim_v = sp.limit(sp.sqrt(V2), r, sp.oo)
    print("(b) lim v/sqrt(a r) =", lim_ratio, "; lim v =", lim_v)
    ok &= lim_ratio == 1 and lim_v == sp.oo

    vtf2 = sp.sqrt(a * mu)
    rs = sp.sqrt(mu / a)
    q = sp.simplify((V2 / vtf2).subs(r, x * rs))
    print("(c) v^2/v_TF^2 in x =", q, "| equals x+1/x:", sp.simplify(q - (x + 1 / x)) == 0)
    ok &= sp.simplify(q - (x + 1 / x)) == 0
    crit = sp.solve(sp.diff(q, x), x)
    print("    stationary x =", crit, "min value =", [q.subs(x, c) for c in crit],
          "second derivative there =", [sp.diff(q, x, 2).subs(x, c) for c in crit])
    ok &= crit == [1] and q.subs(x, 1) == 2
    print("    => v >= sqrt(2) v_TF, equality only at x = 1; v^4/(a mu) at x=1 =", (q**2).subs(x, 1))

    reported = {10: sp.Rational("102.01"), 100: sp.Rational("10002.0001")}
    for xv, rep in reported.items():
        val = (q**2).subs(x, xv)
        print(f"(d) x={xv}: v^4/(a mu) = {val} = {sp.N(val, 12)} | matches reported {rep}: {val == rep}")
        ok &= val == rep

    ao = mu / r**2
    ratio = sp.simplify(((V2 / r) / ao).subs(r, x * rs))
    print("(e) (v^2/r)/a_o =", ratio, "| a/a_o in x =", sp.simplify((a / ao).subs(r, x * rs)))
    ok &= sp.simplify(ratio - (1 + x**2)) == 0

    kep = solve_v2(0)
    print("positive control a=0: v^2 =", kep, kep == mu / r)
    ok &= kep == mu / r

    # paper's own shortcut: a_o*v^2/r = a*a_o  -> cancelling a_o gives v^2/r = a (not v^4 = a mu)
    lhs = sp.solve(sp.Eq(ao * v2 / r, a * ao), v2)
    print("cancel a_o in 'v^2 a_o/r = a G M_o/r^2':  v^2 =", lhs)

    print("\n--- negative controls ---")
    V2k = solve_v2(k / r)
    limk = sp.limit(sp.sqrt(V2k), r, sp.oo)
    print("(i) background a(r)=k/r: v^2 =", V2k, "; lim v =", limk, "(finite -> flat tail detected)")
    ok &= limk == sp.sqrt(k)
    vtf_sub = sp.simplify((v2 / r - a - mu / r**2).subs(v2, sp.sqrt(a * mu)))
    print("(ii) residual of Eq.(24) with v^2 = sqrt(a mu):", vtf_sub, "| zero?", vtf_sub == 0)
    ok &= vtf_sub != 0
    resx = sp.expand(sp.simplify((vtf_sub / a).subs(r, x * rs)))
    cx = sp.solve(sp.diff(resx, x), x)
    print("     residual/a in x =", resx, "| max at x =", cx, "value", [resx.subs(x, c) for c in cx],
          "| at x=1:", resx.subs(x, 1), "| x->oo:", sp.limit(resx, x, sp.oo))
    wrong = sp.Rational("102.02")
    print("(iii) altered reported value 102.02 matches?", (q**2).subs(x, 10) == wrong, "(expect False)")
    ok &= (q**2).subs(x, 10) != wrong

    print("\n--- order-of-magnitude illustration (not a consistency criterion) ---")
    aR = 6.87e-10          # m s^-2, paper p.8, Eq. (22) text
    a_num = aR / (2 * 3.141592653589793)   # a = GM/(2 pi R^2) = a_R/(2 pi)
    GMsun = 1.32712440018e20   # m^3 s^-2 (IAU nominal)
    kpc = 3.0856775814913673e19
    mu_num = 1e11 * GMsun      # constructed galaxy, M_o = 1e11 M_sun
    rs_num = (mu_num / a_num) ** 0.5
    vtf = (a_num * mu_num) ** 0.25
    print(f"a = {a_num:.4e} m/s^2 ; r(x=1) = {rs_num/kpc:.2f} kpc ; v_TF = {vtf/1e3:.1f} km/s")
    for xv in (1, 2, 3, 5):
        print(f"  r = {xv*rs_num/kpc:7.2f} kpc : v = {vtf*(xv+1/xv)**0.5/1e3:6.1f} km/s")
    print("\nALL CRITERIA PASS:", bool(ok))


def show_pdf(path):
    import pymupdf
    d = pymupdf.open(path)
    t = d[8].get_text()
    i = t.find("4.1 Galaxy rotation")
    j = t.find("4.2 Galaxy velocity")
    print("PDF pages:", len(d), "| page 9 has '4.1 Galaxy rotation':", i >= 0, "| '(24)':", "(24)" in t)
    seg = re.sub(r"\s+", " ", t[i:j])
    print("page 9 excerpt (PyMuPDF text, math layout garbled):\n", seg[:1500])
    t8 = re.sub(r"\s+", " ", d[7].get_text())
    m = t8.find("6.87")
    print("\npage 8 excerpt:", t8[max(0, m - 120):m + 60])


if __name__ == "__main__":
    if len(sys.argv) > 1:
        show_pdf(sys.argv[1])
        print()
    main()
