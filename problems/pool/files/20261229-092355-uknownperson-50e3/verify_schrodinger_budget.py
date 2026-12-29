"""Independent verification of Lanfear & Suslov (Physics 2025, 7(2), 19) norm budget (legacy-450b1224d4ce)."""

import cmath
import hashlib
import math
import re
import urllib.request

USER_AGENT = "Mozilla/5.0 (compatible; OpenSciLang-Audit/1.0)"
TIMEOUT = 25


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        assert resp.status == 200, f"Unexpected HTTP status {resp.status} for {url}"
        return resp.read().decode("utf-8", errors="replace")


def strip_tags(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def taylor_step_linear_ode(t: float, y: complex, yp: complex, h: float, v0: complex, v1: complex, order: int = 24):
    """
    Advance y'' = (v0 + v1 * t) * y from t to t + h using an exact Taylor recurrence:
      v(t + s) = a + b * s,  where a = v0 + v1 * t, b = v1.
      (k+2)(k+1) c_{k+2} = a * c_k + b * c_{k-1}  (with c_{-1} = 0).
    """
    a = v0 + v1 * t
    b = v1
    c = [0j] * (order + 1)
    c[0] = y
    c[1] = yp
    for k in range(order - 1):
        prev = c[k - 1] if k >= 1 else 0j
        c[k + 2] = (a * c[k] + b * prev) / ((k + 2) * (k + 1))
    # Evaluate y(t+h) and y'(t+h) via Horner
    y_new = 0j
    for k in range(order, -1, -1):
        y_new = y_new * h + c[k]
    yp_new = 0j
    for k in range(order, 0, -1):
        yp_new = yp_new * h + k * c[k]
    return y_new, yp_new


def propagate(v0: complex, v1: complex, T: float, n_steps: int = 400):
    h = T / n_steps
    y, yp = 1.0 + 0j, 0.5j
    t = 0.0
    traj = [(t, y, yp)]
    for _ in range(n_steps):
        y, yp = taylor_step_linear_ode(t, y, yp, h, v0, v1)
        t += h
        traj.append((t, y, yp))
    return traj


def eval_at(v0: complex, v1: complex, T: float, n_steps: int = 400):
    traj = propagate(v0, v1, T, n_steps)
    _, y, yp = traj[-1]
    return y, yp


def state_metrics(y: complex, yp: complex, t: float, gamma: float):
    A = 1j * yp / y
    reA = A.real
    if reA >= 0.0:
        return reA, float("inf"), float("nan")
    N = math.sqrt(math.pi / (-2.0 * reA)) * math.exp(-2.0 * gamma * t) / abs(y)
    x2 = 1.0 / (-4.0 * reA)
    return reA, N, x2


def simpson_budget(v0: complex, v1: complex, gamma: float, T: float, n_steps: int = 400):
    assert n_steps % 2 == 0
    traj = propagate(v0, v1, T, n_steps)
    h = T / n_steps
    reA0, N0, _ = state_metrics(traj[0][1], traj[0][2], 0.0, gamma)
    reAT, NT, _ = state_metrics(traj[-1][1], traj[-1][2], T, gamma)
    # Composite Simpson's rule for integral of (-2 Im V * <x^2> - 2 gamma) * N
    s = 0.0
    for idx, (t, y, yp) in enumerate(traj):
        reA, N, x2 = state_metrics(y, yp, t, gamma)
        if reA >= 0.0:
            return N0, float("inf"), None, None
        imV = (v0 + v1 * t).imag
        val = (-2.0 * imV * x2 - 2.0 * gamma) * N
        w = 1.0 if idx in (0, n_steps) else (4.0 if idx % 2 == 1 else 2.0)
        s += w * val
    integ = (h / 3.0) * s
    return N0, NT, NT - N0, integ


def bessel_j(nu: float, x: float, terms: int = 70) -> float:
    return sum(
        ((-1) ** k) * ((x / 2.0) ** (2 * k + nu)) / (math.factorial(k) * math.gamma(k + nu + 1.0))
        for k in range(terms)
    )


def main() -> None:
    print("=== 1. MDPI XML verification (Physics 2025, 7(2), 19) ===")
    xml_url = "https://mdpi-res.com/d_attachment/physics/physics-07-00019/article_deploy/physics-07-00019.xml"
    xml = fetch_text(xml_url)
    print(f"XML sha256_16={hashlib.sha256(xml.encode('utf-8')).hexdigest()[:16]} len={len(xml)}")

    eq_hits = {}
    for m in re.finditer(r'<disp-formula[^>]*id="([^"]+)"[^>]*>(.*?)</disp-formula>', xml, re.S):
        lbl = re.search(r"<label>([^<]+)</label>", m.group(2))
        lab = lbl.group(1) if lbl else "?"
        if lab in ("(1)", "(2)", "(21)", "(22)", "(56)", "(85)", "(A31)"):
            eq_hits[lab] = strip_tags(m.group(2))
    for lab in ("(1)", "(2)", "(21)", "(22)", "(56)", "(85)", "(A31)"):
        assert lab in eq_hits, f"Missing equation {lab}"
        print(f"  Eq.{lab}: present ({eq_hits[lab][:110]})")

    body = re.search(r"<body>(.*?)</body>", xml, re.S).group(1)
    app = re.search(r"<app-group>(.*?)</app-group>", xml, re.S).group(1)
    refs = re.search(r"<ref-list>(.*?)</ref-list>", xml, re.S).group(1)
    for kw in ("dissipat", "damp", "complex potential", "self-adjoint"):
        c_body = len(re.findall(kw, body, re.I))
        c_app = len(re.findall(kw, app, re.I))
        print(f"  Keyword {kw!r}: body={c_body}, app={c_app}")
        assert c_body == 0 and c_app == 0
    print("  Keyword 'damp' in ref-list:", len(re.findall("damp", refs, re.I)))
    print("  Appendix C.1 'real-valued functions of time':", len(re.findall("real-valued functions of time", app, re.I)))
    print("  Body 'proceed further formally':", len(re.findall("proceed further formally", body, re.I)))
    print("  Body 'unitarity of the time evolution':", len(re.findall("unitarity of the time evolution", body, re.I)))

    print("\n=== 2. Independent high-order Taylor ODE + Simpson budget (T=2, n=400, order=24) ===")
    cases = [
        ("P0 real  +t x^2 (Eq.2)", 0.0 + 0j, 1.0 + 0j, 0.0),
        ("P1 real  -t x^2 (Eq.21)", 0.0 + 0j, -1.0 + 0j, 0.0),
        ("P2 real static +x^2", 1.0 + 0j, 0.0 + 0j, 0.0),
        ("P3 +t x^2, Im V=0.1", 0.1j, 1.0 + 0j, 0.0),
        ("P4 +t x^2, gamma=0.1", 0.0 + 0j, 1.0 + 0j, 0.1),
        ("P5 +t x^2, Im V=-0.1", -0.1j, 1.0 + 0j, 0.0),
    ]
    T = 2.0
    sqrt_pi = math.sqrt(math.pi)
    for name, v0, v1, gamma in cases:
        N0, NT, dN, integ = simpson_budget(v0, v1, gamma, T, n_steps=400)
        if integ is None:
            print(f"  {name:24s} | N0={N0:.12f} | leaves L2 before T={T}")
            continue
        err_budget = abs(dN - integ)
        print(f"  {name:24s} | N0={N0:.12f} | NT={NT:.12f} | dN={dN:+.3e} | int={integ:+.3e} | |dN-int|={err_budget:.2e}")
        assert err_budget < 1e-10
        if "P0" in name or "P1" in name or "P2" in name:
            assert abs(dN) < 1e-13
        if "P4" in name:
            exact_p4 = sqrt_pi * math.exp(-0.4)
            print(f"    P4 exact sqrt(pi)*exp(-0.4) = {exact_p4:.15f} | |err| = {abs(NT - exact_p4):.2e}")
            assert abs(NT - exact_p4) < 1e-13

    # Analytic closed-form control for P2: y(t) = cosh(t) + (i/2)*sinh(t)
    y_p2, yp_p2 = eval_at(1.0 + 0j, 0.0 + 0j, 2.0, n_steps=200)
    y_p2_exact = cmath.cosh(2.0) + 0.5j * cmath.sinh(2.0)
    print(f"  P2 analytic y(2) check: |y_taylor - y_exact| = {abs(y_p2 - y_p2_exact):.2e}")
    assert abs(y_p2 - y_p2_exact) < 1e-13

    # P5 exact Re A(t) sign change & bisection
    print("\n=== 3. P5 loss of square-integrability (Re A(t) = 0) ===")
    for t_chk in (1.9603, 1.9604):
        y, yp = eval_at(-0.1j, 1.0 + 0j, t_chk, n_steps=400)
        reA = (1j * yp / y).real
        print(f"  t={t_chk:.4f}: Re A = {reA:+.6e}")
    lo, hi = 1.9603, 1.9604
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        ym, ypm = eval_at(-0.1j, 1.0 + 0j, mid, n_steps=400)
        if (1j * ypm / ym).real < 0.0:
            lo = mid
        else:
            hi = mid
    t_star = 0.5 * (lo + hi)
    print(f"  Bisected root Re A(t*) = 0: t* = {t_star:.12f}")
    assert 1.9603 < t_star < 1.9604

    print("\n=== 4. First positive zero of nu'' + t*nu = 0 vs Bessel closed form ===")
    def airylike_zeros(sign: float, tmax: float = 10.0, n: int = 1000):
        # y'' = (sign * t) * y, y(0)=0, y'(0)=1
        h = tmax / n
        t, y, yp = 0.0, 0.0 + 0j, 1.0 + 0j
        for _ in range(n):
            yn, ypn = taylor_step_linear_ode(t, y, yp, h, 0j, complex(sign))
            if t > 0.0 and y.real * yn.real < 0.0:
                a, b = t, t + h
                ya, ypa = y, yp
                for _ in range(60):
                    m = 0.5 * (b - a)
                    ym, ypm = taylor_step_linear_ode(a, ya, ypa, m, 0j, complex(sign))
                    if ya.real * ym.real <= 0.0:
                        b = a + m
                    else:
                        a = a + m
                        ya, ypa = ym, ypm
                return 0.5 * (a + b)
            t, y, yp = t + h, yn, ypn
        return None

    z_inc = airylike_zeros(+1.0, 10.0, 1000)
    z_osc = airylike_zeros(-1.0, 10.0, 1000)
    lo, hi = 2.0, 3.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if bessel_j(1.0 / 3.0, lo) * bessel_j(1.0 / 3.0, mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    j_root = 0.5 * (lo + hi)
    z_bessel = (1.5 * j_root) ** (2.0 / 3.0)
    print(f"  mu'' - t*mu = 0 zero on (0, 10]: {z_inc}")
    print(f"  nu'' + t*nu = 0 first zero (Taylor+bisection): {z_osc:.15f}")
    print(f"  Bessel j_{{1/3,1}} = {j_root:.15f} | (1.5*j)^{{2/3}} = {z_bessel:.15f}")
    print(f"  |z_osc - z_bessel| = {abs(z_osc - z_bessel):.2e}")
    assert z_inc is None and abs(z_osc - z_bessel) < 1e-12

    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
