"""Independent live-source verification script for OpenSciLang record legacy-66dbe6f7ce80
(Moffat 2025 Axioms 14(6), 440: complex Riemannian spacetime horizon redshift).

Fetches publisher open XML (mdpi-res.com HTTP 200) and decodes the literal MathML text
for Eqs. (13), (78), (79), (80), and (82), then independently verifies all complex,
algebraic, unit-scaling, rational, overflow, and Kruskal checks [A]-[G] using Python
standard library (cmath, math, fractions).
Single-threaded standard-library Python only.
"""
import cmath
from fractions import Fraction
import html
import math
import re
import urllib.request

UA = "OpenSciLang-Verifier/1.0"
C = 299792458.0
GM_SUN = 1.32712440018e20


def clean_xml(fragment):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", fragment))).strip()


def main():
    print("=== 1. Publisher open XML check (mdpi-res.com Axioms 14(6), 440) ===")
    xml_url = "https://mdpi-res.com/d_attachment/axioms/axioms-14-00440/article_deploy/axioms-14-00440.xml"
    req = urllib.request.Request(xml_url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=25) as r:
        xml = r.read().decode("utf-8", errors="replace")
    print(f"  HTTP 200, len={len(xml)}")
    print(f"  contains c=1 sentence: {'We choose units with the velocity of light' in xml}")
    for lbl in ["(13)", "(78)", "(79)", "(80)", "(82)"]:
        pat = re.compile(r"<disp-formula[^>]*>(?:(?!<disp-formula).)*?<label>\s*" + re.escape(lbl) + r"\s*</label>(?:(?!</disp-formula>).)*?</disp-formula>", re.S)
        m = pat.search(xml)
        if m:
            print(f"  Eq {lbl}: {clean_xml(m.group(0))}")
        else:
            print(f"  Eq {lbl}: NOT FOUND")

    print("\n=== 2. Independent Algebraic & Numerical Checks ===")
    def rs_m(gm):
        return 2.0 * gm / C ** 2

    def R_eq4(z, a):
        return z * cmath.sqrt(1 - a / z) + a * cmath.log((cmath.sqrt(z) + cmath.sqrt(z - a)) / cmath.sqrt(a))

    def alpha_fn(Rr, xi, a):
        return 1 - a / complex(Rr, xi)

    def z_scalar(xi, a):
        return ((a * a + xi * xi) / (xi * xi)) ** 0.25 - 1.0

    def z_eq80_step2(xi, a):
        return math.sqrt((a * a + xi * xi) / (xi * xi)) - 1.0

    def z_eq82_lit(xi, a):
        return math.sqrt((a * a + xi * xi) / xi) - 1.0

    a = 1.0
    max_err = 0.0
    for z in (complex(3, 0.5), complex(0.4, 0.7), complex(-2, 1.5), complex(10, 0.01)):
        h = 1e-6
        d = (R_eq4(z + h, a) - R_eq4(z - h, a)) / (2 * h)
        tgt = 1 / cmath.sqrt(1 - a / z)
        err = abs(d - tgt)
        max_err = max(max_err, err)
        print(f"  [A] zeta={z}: |dR - 1/sqrt(f)| = {err:.3e}")
    print(f"  [A] max_err={max_err:.3e}, R(2GM)={R_eq4(complex(a, 0), a)}, R(1e-12 i)={R_eq4(complex(0, 1e-12), a)}")

    for x in (0.1, 1.0):
        al = alpha_fn(a, x, a)
        n10 = int(round(x * 10))
        re_ex = Fraction(n10 * n10, 100 + n10 * n10)
        im_ex = Fraction(10 * n10, 100 + n10 * n10)
        print(f"  [B] x={x}: alpha_r={al.real:.6f} (exact {re_ex}, paper: 0), alpha_i={al.imag:.6f} (exact {im_ex}), |alpha|={abs(al):.6f} (x/sqrt(1+x^2)={x/math.sqrt(1+x*x):.6f})")

    for x in (1.0, 0.1, 0.01, 1e-4):
        al = alpha_fn(a, x, a)
        W = 1 / cmath.sqrt(al)
        print(f"  [C] x={x:g}: direct={1/math.sqrt(abs(al))-1:.6g}, quartic={z_scalar(x, a):.6g}, |W-1|={abs(W-1):.6g}, eq80_s2={z_eq80_step2(x, a):.6g}, eq82_lit={z_eq82_lit(x, a):.6g}")

    al_real = alpha_fn(2.0, 0.0, 1.0)
    W_real = 1 / cmath.sqrt(al_real)
    print(f"  [C-neg] real alpha (R_r=2 r_s, xi=0): |W-1|={abs(W_real-1):.12f}, |W|-1={abs(W_real)-1:.12f}, diff={abs(abs(W_real-1)-(abs(W_real)-1)):.3e}")

    rs10 = rs_m(10 * GM_SUN)
    xi10 = 1e-3 * rs10
    for uname, s in (("m", 1.0), ("km", 1e-3), ("cm", 100.0)):
        print(f"  [D] unit={uname}: quartic={z_scalar(xi10*s, rs10*s):.6g}, eq80_s2={z_eq80_step2(xi10*s, rs10*s):.6g}, eq82_lit={z_eq82_lit(xi10*s, rs10*s):.6g}")

    for m in (1, 10, 4.297e6):
        gm = m * GM_SUN
        print(f"  [E] M={m:g}: GM/c^2={gm/C**2:.6g} m, r_s={rs_m(gm):.6g} m, pi*GM/c^3={math.pi*gm/C**3:.6g} s, kappa={C**4/(4*gm):.6g} m/s^2, kappa/c={C**3/(4*gm):.6g} 1/s")

    for xi_i, rs_i in ((2953, 2953), (1, 2953), (2953, 0), (29533, 29533)):
        q = Fraction(rs_i * rs_i + xi_i * xi_i, xi_i * xi_i)
        print(f"  [F] xi={xi_i}, r_s={rs_i}: (1+z)^4={q} (~{float(q):.6g}), z={float(q)**0.25-1:.6g}")
    u16_max_num = 2 * (65535 ** 2)
    u32_max_num = 2 * ((2 ** 32 - 1) ** 2)
    print(f"  [F] u16 max num={u16_max_num} (>u32:{u16_max_num>2**32-1}, <u64:{u16_max_num<2**64})")
    print(f"  [F] u32 max num={u32_max_num} (>u64:{u32_max_num>=2**64})")

    GMv = 0.5
    k = 1.0 / (4.0 * GMv)
    for r in (1.5, 1.0 + 1e-6, 3.0):
        f = 1.0 - 2.0 * GMv / r
        rstar = r + 2.0 * GMv * math.log(abs(r / (2.0 * GMv) - 1.0))
        F_def = abs(f) / (k * k * math.exp(2.0 * k * rstar))
        F_std = 32.0 * (GMv ** 3) / r * math.exp(-r / (2.0 * GMv))
        F_eq13 = 4.0 / (k * k) * f * math.exp(-r / (2.0 * GMv))
        print(f"  [G] r/2GM={r:.6g}: F_def={F_def:.6g}, F_std={F_std:.6g}, F_eq13={F_eq13:.6g}")


if __name__ == "__main__":
    main()
