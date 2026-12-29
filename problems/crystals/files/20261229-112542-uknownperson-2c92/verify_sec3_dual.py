"""Independent check of Section 3 (upper.json for L(80,2) <= -9.131675566769957437089)
for crystals/20261226-121853-gavinnull-395a.
Uses exact Fractions (for rows, residual e, M0, delta, and negative controls)
plus 60-digit mpmath quadrature check of the basis identity.
"""
from fractions import Fraction as F
import json
import math
import pathlib
import sys
import mpmath as mp

import os
REPO = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(os.environ.get("OPENSCI_REPO", pathlib.Path(__file__).resolve().parents[4]))
UPPER_PATH = REPO / "problems/crystals/files/lj-fixed-80/upper.json"
CERT_COST = F(20554596772922367, 2251799813685248)


def cheb_u_all(x: F, m_max: int) -> list[F]:
    """Return [U_0(x), U_1(x), ..., U_{m_max}(x)]."""
    us = [F(1), F(2) * x]
    for _ in range(2, m_max + 1):
        us.append(F(2) * x * us[-1] - us[-2])
    return us[: m_max + 1]


def bj_eval(j: int, k: F) -> F:
    """B_j(k) = sum_{i=0}^j (-1)^{j+i} 2^i C(j, i) k^i / (i+3)!"""
    acc = F(0)
    fact = 6  # 3!
    binom = 1
    p2k = F(1)
    sign = 1 if (j % 2 == 0) else -1
    for i in range(j + 1):
        if i > 0:
            fact *= (i + 3)
            binom = binom * (j - i + 1) // i
            p2k *= (F(2) * k)
        acc += F(sign * binom, fact) * p2k
        sign = -sign
    return acc


def eval_dual(dual_rows: list, d: int, s: int) -> tuple[F, F, F, F]:
    D = d + 3
    n_vars = d + 1
    c_vec = [F(j + 2) for j in range(n_vars)]
    e_vec = list(c_vec)
    M0 = F(0)
    for kind, pt_s, w_s in dual_rows:
        w = F(w_s)
        if w < 0:
            raise RuntimeError(f"negative multiplier {w}")
        if kind == "k":
            k = F(pt_s)
            # Constraint: -6 * p(k) <= 0  =>  row[j] = -6 * B_j(k), rhs = 0
            # Wait: check whether row is -p(k) or -6*p(k) — let's check both by inspecting residual!
            for j in range(n_vars):
                e_vec[j] += w * (F(-6) * bj_eval(j, k))
        elif kind == "x":
            x = F(pt_s)
            # t = (1+x)/2, z = 1/(s^6 (1-t)^3), rhs = z*(t^3 * z / 2 - 1)
            # row[j] = U_{j+1}(x)
            t = (F(1) + x) / F(2)
            z = F(1) / (F(s) ** 6 * (F(1) - t) ** 3)
            rhs = z * (t ** 3 * z / F(2) - F(1))
            us = cheb_u_all(x, n_vars + 1)
            for j in range(n_vars):
                e_vec[j] += w * us[j + 1]
            M0 += w * rhs
        else:
            raise RuntimeError(f"unknown kind {kind}")
    delta = F(2 * (D ** 6)) * sum(abs(v) for v in e_vec)
    bound = M0 / (F(1) + delta)
    return M0, delta, bound, max(abs(v) for v in e_vec)


def main() -> None:
    up = json.loads(UPPER_PATH.read_text(encoding="utf-8"))
    d = int(up["d"])
    s = int(up["s"])
    dual = up["dual"]
    nk = sum(1 for r in dual if r[0] == "k")
    nx = sum(1 for r in dual if r[0] == "x")
    print(f"rows: k={nk}, x={nx}, total={len(dual)}")

    # 60-digit quadrature check of basis identity for j = 0, 5, 20 at u = 0.5
    mp.mp.dps = 60
    max_id_diff = mp.mpf(0)
    u = mp.mpf("0.5")
    th = 2 * mp.atan(u)
    x = mp.cos(th)
    t = (1 + x) / 2
    for j in (0, 5, 20):
        lhs = mp.quad(lambda k: mp.exp(-k) * (k**4) * sum(
            ((-1)**(j+i)) * (2**i) * mp.binomial(j, i) * (k**i) / mp.factorial(i+3) for i in range(j+1)
        ) * mp.sin(k*u)/(k*u), [0, mp.inf])
        rhs = 2 * (t**3) * mp.chebyu(j + 1, x)
        diff = abs(lhs - rhs)
        if diff > max_id_diff:
            max_id_diff = diff
    print(f"basis identity max |quad - 2t^3 U_{{j+1}}| = {mp.nstr(max_id_diff, 4)}")

    # Exact dual check
    M0, delta, bound, maxe = eval_dual(dual, d, s)
    # Note: upper bound on L(d,s) is -C <= M0/(1+delta)
    # Wait: check sign! If L(d,s) = sup (-C), then M0 should be negative (~ -9.131675567)!
    target_ub = F(-9131675566769957437089, 10**21)
    min_gain = F(3600927096216550, 10**18)
    actual_gain = -CERT_COST - bound
    print(f"M0 = {float(M0):.15f}")
    print(f"delta ~ {float(delta):.12e}, delta < 1e-40: {delta < F(1, 10**40)}")
    print(f"bound = M0/(1+delta) <= -9.131675566769957437089: {bound <= target_ub}")
    print(f"actual bound (26 dec): {float(bound):.15f}, diff to target_ub = {float(bound - target_ub):.6e}")
    print(f"gain (-cert_cost - bound) >= 0.003600927096216550: {actual_gain >= min_gain} ({float(actual_gain):.18f})")

    # Negative controls: drop_last and w_up (multiply all w by 1 + 1e-6)
    M0_d, del_d, bnd_d, _ = eval_dual(dual[:-1], d, s)
    print(f"drop_last: M0={float(M0_d):.12f}, delta~{float(del_d):.6e}, delta<1e-40={del_d < F(1, 10**40)}, ok={bnd_d <= target_ub}")
    dual_up = [[k, pt, str(F(w) * F(1000001, 1000000))] for k, pt, w in dual]
    M0_u, del_u, bnd_u, _ = eval_dual(dual_up, d, s)
    print(f"w_up:      M0={float(M0_u):.12f}, delta~{float(del_u):.6e}, delta<1e-40={del_u < F(1, 10**40)}, ok={bnd_u <= target_ub}")


if __name__ == "__main__":
    main()
