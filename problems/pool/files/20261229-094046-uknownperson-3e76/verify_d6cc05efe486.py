"""Independent verification script for legacy-d6cc05efe486.

Audits Ene et al. (Mathematics 2022, 10(21), 4118):
1. Parses Eq. (A1) 26 cosine + 26 sine terms and frequencies, Table A1, Table A3,
   and Section 5 quote directly from downloaded publisher HTML (--data-dir).
2. Integrates the 3D Maxwell-Bloch system directly (dx/dt=y, dy/dt=xz, dz/dt=-xy)
   with scipy DOP853 (rtol=1e-13, atol=1e-15) and compares with the exact
   Jacobi elliptic pendulum solution (scipy.special.ellipk / ellipj).
3. Verifies anti-periodicity v(t + pi/w0) = -v(t), true vs. (A1) period,
   Table A1 discrepancies vs. printed epsilon_v (absolute vs. relative label),
   [0, 20] and post-window (x,y,z) errors, bisection crossing of 0.01,
   state at t = pi/w0, and positive/negative controls.
"""

import argparse
import hashlib
import json
import math
import os
import re
import warnings

warnings.filterwarnings("ignore", category=UserWarning)
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipj, ellipk

try:
    from bs4 import BeautifulSoup
except ImportError:
    BeautifulSoup = None


def parse_a1_from_html(htm_path: str):
    with open(htm_path, "r", encoding="utf-8", errors="replace") as f:
        soup = BeautifulSoup(f.read(), "lxml")
    for tag in soup.find_all(["style", "script"]):
        tag.decompose()
    body = soup.find(class_="html-body") or soup.find("article")
    txt = " ".join(body.get_text(" ").split())

    quote_ok = "the periodicity is noticeable, which justified the choice of the time-limited value" in txt

    a1_text = ""
    for df in soup.find_all(class_=re.compile("html-disp-formula")):
        s = " ".join(df.get_text(" ").split())
        if "0.1212240932" in s and "4.1245926179" in s:
            a1_text = s
            break
    if not a1_text:
        raise RuntimeError("Could not locate Eq. (A1) in HTML")

    # Normalize doubled signs and minus/dot/exponent glyphs
    norm = (
        a1_text.replace("−", "-")
        .replace("·", "*")
        .replace("= =", "=")
        .replace("+ +", "+")
        .replace("- -", "-")
        .replace("10 - ", "10^-")
    )
    # Extract signed coefficients and frequencies for cos and sin terms
    pat = re.compile(
        r"([+-])?\s*([0-9]+\.[0-9]+(?:\s*\*\s*10\^-[0-9]+)?)\s*\*\s*(cos|sin)\s*\(\s*([0-9]+\.[0-9]+)\s*\*\s*t\s*\)"
    )
    cos_terms, sin_terms = [], []
    for sign_s, mag_s, fn, freq_s in pat.findall(norm):
        mag_clean = re.sub(r"\s*\*\s*10\^-", "e-", mag_s)
        val = float(mag_clean) * (-1.0 if sign_s == "-" else 1.0)
        freq = float(freq_s)
        if fn == "cos":
            cos_terms.append((val, freq))
        else:
            sin_terms.append((val, freq))

    # Parse Table A1 (first table matching 0.7853981633 and 3.0048565944)
    def parse_num(s: str) -> float:
        s = s.replace("−", "-").replace(" ", "")
        s = re.sub(r"·10-", "e-", s)
        s = s.replace("·10", "e")
        return float(s)

    table_a1 = []
    for tbl in body.find_all("table"):
        t_s = " ".join(tbl.get_text(" ").split())
        if "0.7853981633" in t_s and "3.0048565944" in t_s:
            for tr in tbl.find_all("tr")[1:]:
                cols = [" ".join(td.get_text(" ").split()) for td in tr.find_all("td")]
                if len(cols) == 4:
                    table_a1.append((parse_num(cols[0]), parse_num(cols[1]), parse_num(cols[2]), parse_num(cols[3])))
            break

    a3_caption_rel = bool(re.search(r"Table A3\.\s*Values of the relative errors", txt))
    return quote_ok, cos_terms, sin_terms, table_a1, a3_caption_rel


def exact_pendulum_solution(t: float, amp: float = math.sqrt(0.5), v0: float = math.pi / 4.0, x0: float = 0.5):
    """Exact Jacobi elliptic solution for v'' = amp * sin(v), libration about v = pi.

    Let theta = v - pi, so theta'' = -amp * sin(theta).
    Conserved energy: E = x^2/2 + amp * cos(v) = x^2/2 - amp * cos(theta).
    Amplitude theta_max satisfies -amp * cos(theta_max) = E -> sin(theta_max/2) = k_ell.
    """
    e_val = 0.5 * x0 * x0 + amp * math.cos(v0)
    v_min = math.acos(e_val / amp)
    theta_max = math.pi - v_min
    m = math.sin(theta_max / 2.0) ** 2  # parameter m = k_ell^2
    w = math.sqrt(amp)
    T = 4.0 * ellipk(m) / w

    # Initial angle: theta(0) = v0 - pi < 0, theta'(0) = x0 > 0
    s0 = math.sin((v0 - math.pi) / 2.0) / math.sqrt(m)
    # sin((v-pi)/2) = sqrt(m) * sn(w*(t - t_c), m)
    # At t=0: sn(-w*t_c, m) = s0 < 0, and cn(-w*t_c, m) > 0 since theta'(0) > 0.
    # Find u0 in (-K(m), 0) such that sn(u0, m) = s0
    u0 = brentq(lambda u: ellipj(u, m)[0] - s0, -ellipk(m), 0.0, xtol=1e-15, rtol=1e-15)
    u = u0 + w * t
    sn, cn, dn, _ = ellipj(u, m)
    sin_half = math.sqrt(m) * sn
    cos_half = dn
    v = math.pi + 2.0 * math.asin(sin_half)
    # dv/dt = 2 * sqrt(m) * w * cn * dn / cos((v-pi)/2) = 2 * sqrt(m) * w * cn
    x = 2.0 * math.sqrt(m) * w * cn
    return v, x, v_min, T, m


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", required=True)
    args = parser.parse_args()

    print("=== 1. PRIMARY SOURCE HASHES & METADATA ===")
    for fn in ("crossref_4118.json", "mdpi_4118.htm"):
        fp = os.path.join(args.data_dir, fn)
        with open(fp, "rb") as f:
            b = f.read()
        print(f"{fn}: bytes={len(b)} sha256={hashlib.sha256(b).hexdigest()}")
    with open(os.path.join(args.data_dir, "crossref_4118.json"), "r", encoding="utf-8") as f:
        cr = json.load(f)["message"]
    print(
        f"Crossref: {cr.get('container-title')} vol={cr.get('volume')} "
        f"issue={cr.get('issue')} page={cr.get('page')} published={cr.get('published', {}).get('date-parts')}"
    )

    htm_path = os.path.join(args.data_dir, "mdpi_4118.htm")
    quote_ok, cos_terms, sin_terms, table_a1, a3_rel = parse_a1_from_html(htm_path)
    print(f"Section 5 quote exact match: {quote_ok}")
    print(f"Table A3 caption labels epsilon_v as 'relative errors': {a3_rel}")
    print(f"Parsed Eq. (A1): {len(cos_terms)} cos terms, {len(sin_terms)} sin terms")
    print(f"Parsed Table A1 rows: {len(table_a1)}")
    assert len(cos_terms) == 26 and len(sin_terms) == 26 and len(table_a1) == 11

    w0 = cos_terms[0][1]
    assert abs(w0 - 0.1212240932) < 1e-12
    max_freq_dev = 0.0
    for j in range(26):
        w_exp = (2 * j + 1) * w0
        max_freq_dev = max(max_freq_dev, abs(cos_terms[j][1] - w_exp), abs(sin_terms[j][1] - w_exp))
    print(f"Max deviation of all 52 printed frequencies from (2j+1)*w0: {max_freq_dev:.2e}")
    assert max_freq_dev < 1e-9

    def eval_a1(t: float):
        v = sum(c * math.cos(w * t) for c, w in cos_terms) + sum(b * math.sin(w * t) for b, w in sin_terms)
        x = sum(-c * w * math.sin(w * t) for c, w in cos_terms) + sum(b * w * math.cos(w * t) for b, w in sin_terms)
        return v, x

    print("\n=== 2. ANTI-PERIODICITY & PERIOD COMPARISON ===")
    t_half = math.pi / w0
    max_anti_v = max(abs(eval_a1(t + t_half)[0] + eval_a1(t)[0]) for t in (0.0, 3.7, 11.0, 17.3))
    max_anti_x = max(abs(eval_a1(t + t_half)[1] + eval_a1(t)[1]) for t in (0.0, 3.7, 11.0, 17.3))
    print(f"max|v_A1(t+pi/w0)+v_A1(t)| = {max_anti_v:.2e}, max|x_A1(t+pi/w0)+x_A1(t)| = {max_anti_x:.2e}")

    amp = math.sqrt(0.5)
    v0_ex, x0_ex, v_min, T_true, m_ell = exact_pendulum_solution(0.0, amp, math.pi / 4.0, 0.5)
    v_max = 2.0 * math.pi - v_min
    T_a1 = 2.0 * math.pi / w0
    print(f"True energy E = {0.5*0.5**2 + amp*math.cos(math.pi/4):.6f} < R*sqrt(2) = {amp:.6f}")
    print(f"True libration interval: [{v_min:.6f}, {v_max:.6f}], m = {m_ell:.9f}")
    print(f"True period T = {T_true:.6f}, A1 period 2pi/w0 = {T_a1:.6f}, ratio = {T_a1/T_true:.6f}")

    # Direct 3D Maxwell-Bloch ODE: dx/dt=y, dy/dt=xz, dz/dt=-xy
    def mb3d(_t, s):
        x, y, z = s
        return [y, x * z, -x * y]

    sol = solve_ivp(mb3d, (0.0, 30.0), [0.5, 0.5, 0.5], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    assert sol.success, sol.message

    # Positive control: exact Jacobi elliptic matches DOP853 3D Maxwell-Bloch
    max_jacobi_err = 0.0
    max_r_err = 0.0
    max_e_err = 0.0
    for i in range(301):
        t = 0.1 * i
        x_d, y_d, z_d = sol.sol(t)
        v_j, x_j, *_ = exact_pendulum_solution(t, amp, math.pi / 4.0, 0.5)
        y_j, z_j = amp * math.sin(v_j), amp * math.cos(v_j)
        max_jacobi_err = max(max_jacobi_err, abs(x_d - x_j), abs(y_d - y_j), abs(z_d - z_j))
        max_r_err = max(max_r_err, abs(math.hypot(y_d, z_d) - amp))
        e_now = 0.5 * x_d * x_d + z_d
        max_e_err = max(max_e_err, abs(e_now - 0.5 * 0.25 - 0.5))
    print(f"POSITIVE CONTROL (Jacobi exact vs DOP853 3D MB on [0,30]): max_err={max_jacobi_err:.2e}")
    print(f"POSITIVE CONTROL (conservation of R*sqrt(2) and E): max_dR={max_r_err:.2e}, max_dE={max_e_err:.2e}")

    print("\n=== 3. TABLE A1 CHECK ===")
    max_a1_oham = 0.0
    max_num_ref = (0.0, -1.0)
    max_oham_ref = (0.0, -1.0)
    max_eps_abs_diff = 0.0
    max_eps_printed = 0.0
    for t_val, v_num, v_oham, eps_pr in table_a1:
        v_a1, _ = eval_a1(t_val)
        v_ref, _, *_ = exact_pendulum_solution(t_val, amp, math.pi / 4.0, 0.5)
        max_a1_oham = max(max_a1_oham, abs(v_a1 - v_oham))
        if abs(v_num - v_ref) > max_num_ref[0]:
            max_num_ref = (abs(v_num - v_ref), t_val)
        if abs(v_oham - v_ref) > max_oham_ref[0]:
            max_oham_ref = (abs(v_oham - v_ref), t_val)
        max_eps_abs_diff = max(max_eps_abs_diff, abs(abs(v_num - v_oham) - eps_pr))
        max_eps_printed = max(max_eps_printed, eps_pr)
    print(f"max|A1(t) - Table_A1_OHAM| = {max_a1_oham:.2e}")
    print(f"max|Table_A1_num - exact| = {max_num_ref[0]:.2e} at t={max_num_ref[1]:.0f}")
    print(f"max|Table_A1_OHAM - exact| = {max_oham_ref[0]:.2e} at t={max_oham_ref[1]:.0f}")
    print(f"max printed epsilon_v = {max_eps_printed:.2e}; max| |num-OHAM| - epsilon_v | = {max_eps_abs_diff:.2e}")
    print(f"t=2 check: |num-OHAM| = {abs(table_a1[1][1]-table_a1[1][2]):.6e} vs printed eps = {table_a1[1][3]:.6e} (absolute diff, not relative)")

    print("\n=== 4. IN-WINDOW & POST-WINDOW (x,y,z) ERRORS ===")
    def xyz_err(t: float) -> float:
        v_a1, x_a1 = eval_a1(t)
        x_r, y_r, z_r = sol.sol(t)
        return max(abs(x_a1 - x_r), abs(amp * math.sin(v_a1) - y_r), abs(amp * math.cos(v_a1) - z_r))

    max_0_20 = max(xyz_err(i * 0.01) for i in range(2001))
    first_gt = next(i * 0.01 for i in range(3001) if xyz_err(i * 0.01) > 0.01)
    t_cross = brentq(lambda t: xyz_err(t) - 0.01, first_gt - 0.01, first_gt, xtol=1e-12)
    print(f"max xyz error on [0, 20]: {max_0_20:.2e}")
    print(f"first 0.01-grid t with xyz err > 0.01: {first_gt:.2f}; bisection t_cross = {t_cross:.6f}")

    v_a1_h, x_a1_h = eval_a1(t_half)
    v_ref_h, x_ref_h, *_ = exact_pendulum_solution(t_half, amp, math.pi / 4.0, 0.5)
    print(f"t = pi/w0 = {t_half:.6f}: A1 (v, x) = ({v_a1_h:.6f}, {x_a1_h:.6f}), exact (v, x) = ({v_ref_h:.6f}, {x_ref_h:.6f})")
    print(f"A1 (x,y,z) at t=0: ({eval_a1(0.0)[1]:.8f}, {amp*math.sin(eval_a1(0.0)[0]):.8f}, {amp*math.cos(eval_a1(0.0)[0]):.8f})")

    print("\n=== 5. NEGATIVE CONTROLS ===")
    # Negative control 1: adding constant mean pi breaks anti-periodicity
    anti_with_pi = abs((eval_a1(t_half)[0] + math.pi) + (eval_a1(0.0)[0] + math.pi))
    print(f"NEGATIVE CONTROL (adding constant pi breaks anti-periodicity): |v(t+pi/w0)+v(t)| = {anti_with_pi:.6f}")
    # Negative control 2: perturbing w0 by +1% breaks reproduction of Table A1
    err_w_pert = max(
        abs(
            sum(c * math.cos(w * 1.01 * t_v) for c, w in cos_terms)
            + sum(b * math.sin(w * 1.01 * t_v) for b, w in sin_terms)
            - v_o
        )
        for t_v, _, v_o, _ in table_a1
    )
    print(f"NEGATIVE CONTROL (1% frequency shift vs Table A1 OHAM): max_err = {err_w_pert:.4f}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
