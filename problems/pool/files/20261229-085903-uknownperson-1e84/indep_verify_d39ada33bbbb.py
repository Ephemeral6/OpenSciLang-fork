#!/usr/bin/env python3
"""Independent verification for pool/legacy-d39ada33bbbb (Tam et al., ACP 26, 4289-4311, 2026).

Parses the official Copernicus JATS XML (acp-26-4289-2026.xml, CC BY 4.0) directly and checks:
  [1] Term counts (shortwave/longwave/rolling/etc.), license, reference DOI, and Sect. 3.1.3 passage.
  [2] Eq. (1) sign convention collision (+F_2x / lambda vs -F_2x / lambda) under downward-positive flux.
  [3] Variance-partition algebraic identity for Eq. (4) vs Var(A+B+D) - Var(A+B) (exact Fractions).
  [4] Table F1 direct XML parsing: exact +-0.005 rounding intervals for 7-row mean & SD, 120-subset
      search (ddof=0 and ddof=1), and bilinear symmetry (mod x modelavg vs modelavg x mod).
  [5] Pattern effect Delta_lambda = lambda_eq - lambda_hist for every Table F1 row.
  [6] 60-month centered rolling-mean boundary loss & OLS slope distortion witness.
"""

from fractions import Fraction as F
from itertools import combinations, product
import hashlib
import math
import pathlib
import re


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def clean(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", s)).strip()


def pop_mean(xs):
    return sum(xs) / len(xs)


def pop_var(xs):
    m = pop_mean(xs)
    return sum((x - m) ** 2 for x in xs) / len(xs)


def pop_cov(xs, ys):
    mx, my = pop_mean(xs), pop_mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / len(xs)


def sd_bounds(vals, half_w: float, ddof: int):
    n = len(vals)
    vf = [float(v) for v in vals]
    max_v = 0.0
    for signs in product((-1.0, 1.0), repeat=n):
        xs = [vf[i] + signs[i] * half_w for i in range(n)]
        m = sum(xs) / n
        v = sum((x - m) ** 2 for x in xs) / (n - ddof)
        if v > max_v:
            max_v = v

    def clamped(mu: float) -> float:
        xs = [min(max(mu, v - half_w), v + half_w) for v in vf]
        m = sum(xs) / n
        return sum((x - m) ** 2 for x in xs) / (n - ddof)

    a, b = min(vf) - half_w, max(vf) + half_w
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(100):
        c = b - phi * (b - a)
        d = a + phi * (b - a)
        if clamped(c) < clamped(d):
            b = d
        else:
            a = c
    return math.sqrt(clamped(0.5 * (a + b))), math.sqrt(max_v)


def ols_slope(xs, ys) -> float:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def main() -> None:
    xml_path = pathlib.Path("acp-26-4289-2026.xml")
    if not xml_path.exists():
        xml_path = pathlib.Path(__file__).with_name("acp-26-4289-2026.xml")
    raw_bytes = xml_path.read_bytes()
    raw = raw_bytes.decode("utf-8", errors="replace")
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", raw))
    sha = hashlib.sha256(raw_bytes).hexdigest()
    print(f"XML file: acp-26-4289-2026.xml ({len(raw_bytes)} bytes, SHA-256={sha})")

    # [1] Term counts, license, Sect. 3.1.3, reference DOI
    print("\n[1] Text/metadata checks directly from acp-26-4289-2026.xml")
    lics = sorted(set(re.findall(r"creativecommons\.org/licenses/[^\"<\s]+", raw)))
    print(f"  license URIs: {lics}")
    for kw in ["shortwave", "longwave", "smooth", "running mean", "moving average", "rolling mean", "60-month", "5-year", "4417809", "19208551"]:
        cnt = len(re.findall(re.escape(kw), plain, flags=re.I))
        print(f"  keyword {kw!r}: {cnt} hits")
    m_eis = re.search(r"0\.49.{0,220}0\.69.{0,120}1\.13", plain)
    if m_eis:
        print(f"  Sect. 3.1.3 snippet: {m_eis.group(0)[:320]}")
    m_doi = re.search(r".{0,90}zenodo\.4417809.{0,90}", plain, flags=re.I)
    if m_doi:
        print(f"  Zenodo ref snippet: {m_doi.group(0)}")
    m_eq2 = re.search(r"summing all local responses.{0,120}", plain, flags=re.I)
    if m_eq2:
        print(f"  Eq. (2) text snippet: {m_eq2.group(0)}")

    # [2] Eq. (1) sign convention collision
    print("\n[2] Eq. (1) sign convention collision (downward-positive flux)")
    f2x = F(37, 10)
    lam_hist = F(-9, 5)
    d_lam = F(3, 5)
    lam_eq = lam_hist + d_lam
    ecs_phys_hist, ecs_phys_eq = -f2x / lam_hist, -f2x / lam_eq
    ecs_lit_hist, ecs_lit_eq = f2x / lam_hist, f2x / lam_eq
    check(ecs_phys_eq > ecs_phys_hist > 0, "physical ECS must be positive and increase with Delta_lambda > 0")
    check(ecs_lit_eq < ecs_lit_hist < 0, "literal Eq. (1) gives negative ECS decreasing with Delta_lambda > 0")
    print(f"  F_2x={float(f2x):.1f}, lam_hist={float(lam_hist):+.1f}, d_lam={float(d_lam):+.1f} => lam_eq={float(lam_eq):+.1f} W m^-2 K^-1")
    print(f"  Physical -F_2x/lam: hist={float(ecs_phys_hist):+.4f} K -> eq={float(ecs_phys_eq):+.4f} K (dECS={float(ecs_phys_eq-ecs_phys_hist):+.4f} K)")
    print(f"  Literal  +F_2x/lam: hist={float(ecs_lit_hist):+.4f} K -> eq={float(ecs_lit_eq):+.4f} K (dECS={float(ecs_lit_eq-ecs_lit_hist):+.4f} K)")
    print(f"  At Table F1 AMIP lam=-0.37: +F_2x/lam={float(f2x/F('-0.37')):+.2f} K vs -F_2x/lam={float(-f2x/F('-0.37')):+.2f} K")

    # [3] Eq. (4) variance-partition exact Fraction witnesses
    print("\n[3] Eq. (4) variance-partition algebraic witnesses (exact Fractions)")
    # Witness 3a: inter-CCF sensitivity covariance sits inside Var(A), epsilon = 0
    k1 = [F(0), F(0), F(2), F(2)]
    k2 = [F(0), F(0), F(2), F(2)]
    c1 = [F(1)] * 4
    c2 = [F(1)] * 4
    lam_a = [k1[i] * c1[i] + k2[i] * c2[i] for i in range(4)]
    a_1 = [(k1[i] - pop_mean(k1)) * pop_mean(c1) for i in range(4)]
    a_2 = [(k2[i] - pop_mean(k2)) * pop_mean(c2) for i in range(4)]
    a_tot = [a_1[i] + a_2[i] for i in range(4)]
    b_tot = [F(0)] * 4
    eps_3a = pop_var(lam_a) - pop_var(a_tot) - pop_var(b_tot)
    cov_12 = 2 * pop_cov(a_1, a_2)
    check(cov_12 == F(2) and eps_3a == F(0), "inter-CCF cov belongs to Var(A)")
    print(f"  3a (C'=0, K1=K2): 2*Cov(A1,A2)={cov_12}, Var(lam)={pop_var(lam_a)}, Var(A)={pop_var(a_tot)}, eps_Eq4={eps_3a}")

    # Witness 3b: Var(A+B+D) - Var(A+B) cancels 2*Cov(A,B)
    k_c = [F(0), F(1), F(1), F(2)]
    c_c = [F(0), F(1), F(1), F(2)]
    lam_c = [k_c[i] * c_c[i] for i in range(4)]
    a_c = [(k_c[i] - pop_mean(k_c)) * pop_mean(c_c) for i in range(4)]
    b_c = [pop_mean(k_c) * (c_c[i] - pop_mean(c_c)) for i in range(4)]
    d_c = [(k_c[i] - pop_mean(k_c)) * (c_c[i] - pop_mean(c_c)) for i in range(4)]
    eps_eq4_c = pop_var(lam_c) - (pop_var(a_c) + pop_var(b_c))
    var_diff_c = pop_var(lam_c) - pop_var([a_c[i] + b_c[i] for i in range(4)])
    cov_ab = 2 * pop_cov(a_c, b_c)
    check(eps_eq4_c == F(5, 4) and var_diff_c == F(1, 4) and eps_eq4_c - var_diff_c == cov_ab == F(1), "variance diff witness failed")
    print(f"  3b (1-CCF K'=C'=(-1,0,0,1)): Var(lam)={pop_var(lam_c)}, 2*Cov(A,B)={cov_ab}, Var(D)={pop_var(d_c)}, eps_Eq4={eps_eq4_c} vs Var(lam)-Var(A+B)={var_diff_c}")

    # Control 3c: orthogonal A and B => exact agreement
    kp = [F(0), F(0), F(2), F(2)]
    cp = [F(0), F(2), F(0), F(2)]
    lamp = [kp[i] * cp[i] for i in range(4)]
    ap = [(kp[i] - pop_mean(kp)) * pop_mean(cp) for i in range(4)]
    bp = [pop_mean(kp) * (cp[i] - pop_mean(cp)) for i in range(4)]
    check(pop_cov(ap, bp) == 0 and (pop_var(lamp) - pop_var(ap) - pop_var(bp)) == (pop_var(lamp) - pop_var([ap[i]+bp[i] for i in range(4)])), "orthogonal control failed")
    print("  3c (control, Cov(A,B)=0): both formulas identically equal Var(D)=1")

    # [4] Table F1 direct XML parse + rounding intervals + 120-subset search + bilinear symmetry
    print("\n[4] Table F1 parsed directly from acp-26-4289-2026.xml")
    tables = list(re.finditer(r"<oasis:table[^>]*>.*?</oasis:table>", raw, flags=re.S))
    check(len(tables) >= 2, "expected >=2 oasis:table elements")
    t_f1 = tables[1].group(0)
    data = []
    printed_mean = None
    for rm in re.finditer(r"<oasis:row[^>]*>(.*?)</oasis:row>", t_f1, flags=re.S):
        cells = [clean(c) for c in re.findall(r"<oasis:entry[^>]*>(.*?)</oasis:entry>", rm.group(1), flags=re.S)]
        if len(cells) == 9:
            name = cells[0]
            vals = [F(x.replace(" ", "").replace("\u2212", "-")) for x in cells[1:]]
            if name == "Mean":
                printed_mean = vals
            else:
                data.append((name, vals))
    check(len(data) == 7 and printed_mean is not None, "expected 7 rows + Mean row in Table F1")
    exps = [("AMIP", 0, 1), ("Hist", 2, 3), ("Fast", 4, 5), ("Slow", 6, 7)]
    h = F(1, 200)
    for lbl, mi, si in exps:
        col_m = [v[mi] for _, v in data]
        m7 = sum(col_m) / 7
        pm, ps = printed_mean[mi], printed_mean[si]
        compat = (m7 - h <= pm + h) and (m7 + h >= pm - h)
        s0_lo, s0_hi = sd_bounds(col_m, 0.005, ddof=0)
        s1_lo, s1_hi = sd_bounds(col_m, 0.005, ddof=1)
        print(f"  {lbl}: 7-row mean={float(m7):+.4f} [{float(m7-h):+.4f},{float(m7+h):+.4f}] vs printed={float(pm):+.2f} compat={compat} | sd0=[{s0_lo:.4f},{s0_hi:.4f}] sd1=[{s1_lo:.4f},{s1_hi:.4f}] printed_SD={float(ps):.2f}")
    amip_gap = (sum(v[0] for _, v in data) / 7 - h) - (printed_mean[0] + h)
    slow_gap = (printed_mean[6] - h) - (sum(v[6] for _, v in data) / 7 + h)
    check(amip_gap == F(1, 140) and slow_gap == F(1, 140), "expected exact 1/140 gap for AMIP and Slow")
    print(f"  Exact rounding-interval gap: AMIP={amip_gap} ({float(amip_gap):.5f}), Slow={slow_gap} ({float(slow_gap):.5f}) W m^-2 K^-1")

    for ddof in (0, 1):
        hits = []
        for k in range(2, 8):
            for comb in combinations(range(7), k):
                ok = True
                for _, mi, si in exps:
                    sub = [data[i][1][mi] for i in comb]
                    m = sum(sub) / k
                    pm, ps = printed_mean[mi], float(printed_mean[si])
                    if not ((m - h <= pm + h) and (m + h >= pm - h)):
                        ok = False
                        break
                    slo, shi = sd_bounds(sub, 0.005, ddof=ddof)
                    if not ((slo <= ps + 0.005) and (shi >= ps - 0.005)):
                        ok = False
                        break
                if ok:
                    hits.append(comb)
        print(f"  120-subset search (ddof={ddof}): {len(hits)} matches -> {[[data[i][0] for i in range(7) if i not in c] for c in hits]}")

    # Bilinear symmetry: row 1 (mod x modelavg) vs row 2 (modelavg x mod)
    print("  Bilinear symmetry check (Row 2 vs Row 3):")
    for lbl, mi, _ in exps:
        r2, r3 = data[1][1][mi], data[2][1][mi]
        disj = (r2 + h < r3 - h) or (r3 + h < r2 - h)
        print(f"    {lbl}: {data[1][0]}={float(r2):+.2f} vs {data[2][0]}={float(r3):+.2f} | strictly_disjoint={disj}")

    # [5] Pattern effect Delta_lambda = lambda_eq - lambda_hist
    print("\n[5] Pattern effect Delta_lambda = lambda_eq - lambda_hist")
    for name, v in data:
        print(f"  {name:<18}: Fast-Hist={float(v[4]-v[2]):+.2f}, Slow-Hist={float(v[6]-v[2]):+.2f}, Slow-AMIP={float(v[6]-v[0]):+.2f}")

    # [6] 60-month centered rolling-mean impact witness
    print("\n[6] 60-month centered rolling-mean boundary loss & OLS slope distortion")
    w = 60
    drop = w - 1
    for lbl, nmo in [("AMIP/Hist (27 yr)", 324), ("4xCO2-fast (20 yr)", 240), ("4xCO2-slow slice(240,1752) (126 yr)", 1512)]:
        print(f"  {lbl}: drops {drop}/{nmo} ({drop/nmo*100:.2f}%)")
    ts = [k / 12.0 for k in range(240)]
    ts_r = ts[30 : 240 - 29]
    tg = [4.0 * (1.0 - math.exp(-t / 4.0)) for t in ts]
    ccf_lin = list(ts)
    roll = lambda ys: [sum(ys[k : k + w]) / w for k in range(len(ys) - w + 1)]
    r_raw = ols_slope(ts, ccf_lin) / ols_slope(ts, tg)
    r_sm = ols_slope(ts_r, roll(ccf_lin)) / ols_slope(ts_r, roll(tg))
    print(f"  20-yr exp T_g (tau=4 yr) + linear CCF: dTg/dt bias={(ols_slope(ts_r, roll(tg))/ols_slope(ts, tg)-1)*100:+.2f}%, dCCF/dTg inflation={(r_sm/r_raw-1)*100:+.2f}%")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
