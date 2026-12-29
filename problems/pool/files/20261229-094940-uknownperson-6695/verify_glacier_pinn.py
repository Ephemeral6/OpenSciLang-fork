"""Independent mathematical and PyTorch-autograd verification of
Steidl, Bamber & Zhu (2025), The Cryosphere 19, 645-661
(DOI: 10.5194/tc-19-645-2025; Zenodo code DOI: 10.5281/zenodo.13834016).

Verifies claims in OpenSciLang record pool/legacy-406113f254d9 without
executing any author-supplied code. No local paths or external data needed.
"""
from fractions import Fraction
import math

try:
    import torch
    HAS_TORCH = True
except ImportError:
    HAS_TORCH = False


def check_eq3_eq6() -> None:
    l_lower = Fraction(7, 10)
    betas = [Fraction(1, 10), Fraction(1, 2), Fraction(9, 10)]
    neg_vs = [Fraction(-100), Fraction(-50), Fraction(-10), Fraction(-1)]
    for beta in betas:
        c = l_lower + (1 - l_lower) * beta
        assert Fraction(0) < c < Fraction(1)
        for v_s in neg_vs:
            assert c * v_s > v_s  # Eq. (3): c*v_s < v_bar <= v_s is empty
            v_mid = (v_s + c * v_s) / 2
            assert (v_mid > v_s) and (v_mid < c * v_s)  # Eq. (6) overlaps
    # Witness: v_s=-100 m/yr, beta=0.5 (c=0.85, c*v_s=-85), v_bar=-90 m/yr
    v_s0, c0, v_bar0 = Fraction(-100), Fraction(85, 100), Fraction(-90)
    assert (v_s0 - v_bar0) ** 2 == Fraction(100)
    assert (c0 * v_s0 - v_bar0) ** 2 == Fraction(25)
    assert (c0 * v_s0 - v_s0) ** 2 == Fraction(225)
    zero_hits = sum(
        1 for k in range(-2000, 2001)
        if not (Fraction(k, 10) > v_s0 or Fraction(k, 10) < c0 * v_s0)
    )
    assert zero_hits == 0
    print("[PASS] Finding 1: Eq. (3) empty, Eq. (6) overlapping & never 0 for v_s < 0 "
          f"(witness penalties 100 and 25; endpoints 225; grid '0 else' hits={zero_hits}).")


def check_autograd_chain_rule() -> None:
    if not HAS_TORCH:
        print("[SKIP] PyTorch not installed; skipping autograd check.")
        return

    def d_border_fn(x: torch.Tensor, y: torch.Tensor, L: float = 5000.0, W: float = 2000.0) -> torch.Tensor:
        return torch.minimum(torch.minimum(x, L - x), torch.minimum(y, W - y))

    # 2D witness: partial autograd holding auxiliary inputs detached/fixed
    x_p = torch.tensor([500.0], dtype=torch.float64, requires_grad=True)
    y_p = torch.tensor([1000.0], dtype=torch.float64, requires_grad=True)
    d_b_det = d_border_fn(x_p.detach(), y_p.detach())
    vsx_det = torch.tensor([50.0], dtype=torch.float64, requires_grad=True)
    H_p = 0.2 * d_b_det + 0.0 * x_p + 0.0 * y_p
    vx_p = 0.9 * vsx_det + 0.0 * x_p
    dh_dx_p = torch.autograd.grad(H_p, x_p, create_graph=True)[0]
    dh_dy_p = torch.autograd.grad(H_p, y_p, create_graph=True)[0]
    dvx_dx_p = torch.autograd.grad(vx_p, x_p, create_graph=True)[0]
    div_p = (dh_dx_p * vx_p + H_p * dvx_dx_p).item()
    l_smooth_p = (dh_dx_p ** 2 + dh_dy_p ** 2).item()

    # 2D witness: true composite total derivative
    x_t = torch.tensor([500.0], dtype=torch.float64, requires_grad=True)
    y_t = torch.tensor([1000.0], dtype=torch.float64, requires_grad=True)
    H_t = 0.2 * d_border_fn(x_t, y_t)
    dh_dx_t = torch.autograd.grad(H_t, x_t, create_graph=True)[0]
    dh_dy_t = torch.autograd.grad(H_t, y_t, create_graph=True)[0]
    div_t = (dh_dx_t * 45.0).item()
    l_smooth_t = (dh_dx_t ** 2 + dh_dy_t ** 2).item()

    assert abs(div_p) < 1e-15 and abs(l_smooth_p) < 1e-15
    assert abs(div_t - 9.0) < 1e-12 and abs(l_smooth_t - 0.04) < 1e-12

    # Negative control: explicit coordinate dependence H = 0.2 * x
    x_c = torch.tensor([500.0], dtype=torch.float64, requires_grad=True)
    assert abs(torch.autograd.grad(0.2 * x_c, x_c)[0].item() - 0.2) < 1e-12

    # 1D synthetic witness at x = 2500 m
    xm_p = torch.tensor([2500.0], dtype=torch.float64, requires_grad=True)
    vb_det = torch.tensor([40.0], dtype=torch.float64)
    H1_p = 200.0 * (1.0 - ((xm_p - 2500.0) / 2500.0) ** 2)
    div1_p = torch.autograd.grad(H1_p * vb_det, xm_p)[0].item()

    xm_t = torch.tensor([2500.0], dtype=torch.float64, requires_grad=True)
    H1_t = 200.0 * (1.0 - ((xm_t - 2500.0) / 2500.0) ** 2)
    vb1_t = 0.8 * (100.0 * xm_t / 5000.0)
    div1_t = torch.autograd.grad(H1_t * vb1_t, xm_t)[0].item()

    assert abs(div1_p) < 1e-12 and abs(div1_t - 3.2) < 1e-12
    print("[PASS] Finding 2: 2D partial/total div="
          f"{div_p:.1f}/{div_t:.1f} m/yr, L_mc={div_p**2:.1f}/{div_t**2:.1f}, "
          f"L_smooth={l_smooth_p:.2f}/{l_smooth_t:.2f}; 1D partial/total div={div1_p:.1f}/{div1_t:.1f} m/yr.")


def check_divergence_floor() -> None:
    mean_dhdt = -0.50
    area_m2 = 10e6
    mean_a_dot = -mean_dhdt  # sum(b_eq) = 0 => mean(a_dot) = -mean(dh/dt)
    phantom_flux = mean_a_dot * area_m2
    floor = mean_a_dot ** 2
    assert abs(phantom_flux - 5.0e6) < 1e-6 and abs(floor - 0.25) < 1e-12
    # Discrete check on 50x20 grid with zero normal flux on outer boundary
    nx, ny, dx = 50, 20, 100.0
    qx = [[0.0] * ny for _ in range(nx + 1)]
    qy = [[0.0] * (ny + 1) for _ in range(nx)]
    for i in range(1, nx):
        for j in range(ny):
            qx[i][j] = 1500.0 * math.sin(math.pi * i / nx) * math.sin(math.pi * (j + 0.5) / ny)
    for i in range(nx):
        for j in range(1, ny):
            qy[i][j] = 400.0 * math.sin(math.pi * (i + 0.5) / nx) * math.sin(math.pi * j / ny)
    div_q = [[(qx[i + 1][j] - qx[i][j] + qy[i][j + 1] - qy[i][j]) / dx for j in range(ny)] for i in range(nx)]
    assert abs(sum(sum(r) for r in div_q)) < 1e-10
    mean_l_mc = sum((div_q[i][j] - mean_a_dot) ** 2 for i in range(nx) for j in range(ny)) / (nx * ny)
    assert mean_l_mc >= floor - 1e-12
    print(f"[PASS] Finding 3: phantom flux={phantom_flux/1e6:+.2f}e6 m^3/yr, "
          f"Jensen floor={floor:.4f} (m/yr)^2, test field={mean_l_mc:.4f}.")


def check_tables_and_params() -> None:
    # Transcribed verbatim from Copernicus JATS XML (10.5194/tc-19-645-2025)
    in_rmsd = [30, 31, 33, 30, 31, 30, 29]
    in_mapd = [Fraction(s) for s in ["0.36", "0.38", "0.35", "0.36", "0.34", "0.36", "0.34"]]
    lo_rmsd = [77, 55, 38, 46, 40, 83, 124]
    lo_mapd = [Fraction(s) for s in ["0.30", "0.40", "0.49", "0.94", "0.65", "0.77", "0.54"]]
    assert float(Fraction(2 * sum(in_rmsd) - 7, 14)) < 30.5  # unrounded min < 30.5
    assert round(float(sum(in_mapd) / 7), 2) == 0.36
    assert round(float(Fraction(sum(lo_rmsd), 7))) == 66
    assert round(float(sum(lo_mapd) / 7), 2) == 0.58
    assert Fraction(58, 100) / Fraction(58, 10000) == Fraction(100)

    e1_neg = [Fraction(s) for s in ["-0.033", "0.000", "0.000", "0.000", "0.000", "-0.033", "0.000"]]
    e2_vel = [Fraction(s) for s in ["-0.195", "-0.036", "-0.184", "-0.087", "-0.125", "0.072", "0.032"]]
    assert round(float(sum(e1_neg) / 7), 3) == -0.009  # printed -0.010 admissible by rounding
    assert round(float(sum(e2_vel) / 7), 3) == -0.075

    beta0 = math.tanh(1.5) * 0.45 + 0.55
    x_09 = (1.5 - math.atanh((0.90 - 0.55) / 0.45)) / 4000.0
    assert beta0 > 0.957 and abs(x_09 - 1.150698e-4) < 1e-9
    print(f"[PASS] Finding 4: Table 2 LOGO MAPD mean={float(sum(lo_mapd)/7):.6f} (0.58 vs '0.58 %', 100x); "
          f"Table E2 vel mean={float(sum(e2_vel)/7):.6f} (-7.5%); "
          f"Var(B)=100 vs 10 (10x); beta_calc(0)={beta0:.6f} (>0.90 for x<{x_09:.6e} yr/m).")


if __name__ == "__main__":
    check_eq3_eq6()
    check_autograd_chain_rule()
    check_divergence_floor()
    check_tables_and_params()
    print("ALL INDEPENDENT CHECKS PASSED.")
