"""Independent verification of BLDFM (Schlutow et al., 2026, GMD 19, 6259-6273).
Implements Eqs. (8), (19)-(22), (30), (32), (A1)-(A6) directly from the paper.
Does NOT import or execute any BLDFM code. Single-threaded, low RAM, zero network calls.
"""
from fractions import Fraction
import math
import numpy as np


def propagate_constant(lx, ly, u, v, kx, ky, kz, dz_arr, mode="code"):
    """Single-step propagator matrix entries for each (ny, nx) mode and each layer dz.
    M = [[0, -1/Kz], [eta, 0]], eta = -(kx*lx^2 + ky*ly^2) - i*(u*lx + v*ly).
    """
    eta = -(kx * lx**2 + ky * ly**2) - 1j * (u * lx + v * ly)
    kzinv = 1.0 / kz
    # Compute cumulative transfer matrix T = [[t11, t12], [t21, t22]] from z0 to zm (or zt)
    t11 = np.ones_like(eta, dtype=np.complex128)
    t12 = np.zeros_like(eta, dtype=np.complex128)
    t21 = np.zeros_like(eta, dtype=np.complex128)
    t22 = np.ones_like(eta, dtype=np.complex128)
    for dzi in dz_arr:
        if mode == "ei":
            lam = np.sqrt(eta * kzinv)
            # handle lam == 0
            s = np.where(np.abs(lam) > 0, np.sin(lam * dzi) / np.where(np.abs(lam) > 0, lam, 1.0), dzi)
            c = np.cos(lam * dzi)
            a = c
            b = -kzinv * s
            cm = eta * s
            d = c
        elif mode == "code":
            a = 1.0 - 0.5 * kzinv * eta * dzi**2
            b = -kzinv * dzi - (1.0 / 6.0) * kzinv**2 * eta * dzi**3
            cm = eta * dzi - (1.0 / 6.0) * kzinv * eta**2 * dzi**3
            d = 1.0 - 0.5 * kzinv * eta * dzi**2
        elif mode == "appA":
            a = 1.0 - 0.5 * kzinv * eta * dzi**2
            b = -kzinv * dzi + (1.0 / 6.0) * kzinv**2 * eta * dzi**3
            cm = eta * dzi - (1.0 / 6.0) * kzinv * eta**2 * dzi**3
            d = 1.0 - 0.5 * kzinv * eta * dzi**2
        else:
            raise ValueError(mode)
        # T_new = P_i @ T
        nt11 = a * t11 + b * t21
        nt12 = a * t12 + b * t22
        nt21 = cm * t11 + d * t21
        nt22 = cm * t12 + d * t22
        t11, t12, t21, t22 = nt11, nt12, nt21, nt22
    return t11, t12, t21, t22


def propagate_variable(lx, ly, u_arr, v_arr, k_arr, dz_arr, mode="code", midpoint=False):
    """Integrate d/dz [phi; q] = M(z) [phi; q] over variable-coefficient layers."""
    t11 = np.ones_like(lx, dtype=np.complex128)
    t12 = np.zeros_like(lx, dtype=np.complex128)
    t21 = np.zeros_like(lx, dtype=np.complex128)
    t22 = np.ones_like(lx, dtype=np.complex128)
    for i, dzi in enumerate(dz_arr):
        if midpoint:
            ui = 0.5 * (u_arr[i] + u_arr[i + 1])
            vi = 0.5 * (v_arr[i] + v_arr[i + 1])
            ki = 0.5 * (k_arr[i] + k_arr[i + 1])
        else:
            ui, vi, ki = u_arr[i], v_arr[i], k_arr[i]
        eta = -(ki * lx**2 + ki * ly**2) - 1j * (ui * lx + vi * ly)
        kzinv = 1.0 / ki
        if mode == "ei":
            lam = np.sqrt(eta * kzinv)
            s = np.where(np.abs(lam) > 0, np.sin(lam * dzi) / np.where(np.abs(lam) > 0, lam, 1.0), dzi)
            c = np.cos(lam * dzi)
            a, b, cm, d = c, -kzinv * s, eta * s, c
        elif mode == "code":
            a = 1.0 - 0.5 * kzinv * eta * dzi**2
            b = -kzinv * dzi - (1.0 / 6.0) * kzinv**2 * eta * dzi**3
            cm = eta * dzi - (1.0 / 6.0) * kzinv * eta**2 * dzi**3
            d = 1.0 - 0.5 * kzinv * eta * dzi**2
        elif mode == "appA":
            a = 1.0 - 0.5 * kzinv * eta * dzi**2
            b = -kzinv * dzi + (1.0 / 6.0) * kzinv**2 * eta * dzi**3
            cm = eta * dzi - (1.0 / 6.0) * kzinv * eta**2 * dzi**3
            d = 1.0 - 0.5 * kzinv * eta * dzi**2
        nt11 = a * t11 + b * t21
        nt12 = a * t12 + b * t22
        nt21 = cm * t11 + d * t21
        nt22 = cm * t12 + d * t22
        t11, t12, t21, t22 = nt11, nt12, nt21, nt22
    return t11, t12, t21, t22


def solve_bc(t11, t12, t21, t22, q0_hat, eta_top, kz_top):
    """Apply top radiation BC: q(zT) = -sqrt(-eta*Kz) * phi(zT)  (decaying mode: d phi/dz = -sigma phi => q = -Kz dphi/dz = +Kz*sigma*phi).
    Check sign: phi ~ exp(-sigma z), sigma = sqrt(-eta/Kz) with Re(sigma) >= 0.
    q = -Kz * (-sigma) * phi = +Kz * sigma * phi.
    Let's verify: (t21 - Kz*sigma*t11)*phi0 + (t22 - Kz*sigma*t12)*q0 = 0
    => phi0 = -(t22 - Kz*sigma*t12)/(t21 - Kz*sigma*t11) * q0.
    """
    sigma = np.sqrt(-eta_top / kz_top)
    sigma = np.where(sigma.real < 0, -sigma, sigma)
    denom = t21 - kz_top * sigma * t11
    phi0 = -(t22 - kz_top * sigma * t12) / denom * q0_hat
    return phi0


def section_a_exact_fraction():
    print("=== A. Exact rational check (K=1, eta=-1, dz=1/2) ===")
    K = Fraction(1, 1)
    eta = Fraction(-1, 1)
    dz = Fraction(1, 2)
    b_appA = -dz / K + eta * dz**3 / (6 * K**2)
    b_code = -dz / K - eta * dz**3 / (6 * K**2)
    b_exact = -math.sinh(0.5)
    print(f"b_appA  = {b_appA} ({float(b_appA):.8f})")
    print(f"b_code  = {b_code} ({float(b_code):.8f})")
    print(f"diff    = {b_code - b_appA} ({float(b_code - b_appA):.8f})")
    print(f"b_exact = -sinh(0.5) = {b_exact:.8f}")


def section_b_order():
    print("\n=== B. Single-mode temporal/vertical order (u=(4,1), K=1.6, mu=(0.3,0.1), Lz=10 m) ===")
    u, v, K = 4.0, 1.0, 1.6
    lx = np.array(0.3)
    ly = np.array(0.1)
    eta = -(K * lx**2 + K * ly**2) - 1j * (u * lx + v * ly)
    sigma = np.sqrt(-eta / K)
    if sigma.real < 0:
        sigma = -sigma
    # Exact analytic solution for radiation BC: phi(z) = q0/(K*sigma) * exp(-sigma*z)
    q0 = 1.0
    phi_exact_zm = q0 / (K * sigma) * np.exp(-sigma * 10.0)
    # Propagate from 0 to 10 m with exact phi(0) = q0/(K*sigma), q(0) = q0
    # Apply radiation BC at top (same as BLDFM) to avoid growing-mode amplification
    steps_list = [16, 32, 64, 128, 256]
    errs = {"code": [], "appA": []}
    for nsteps in steps_list:
        dz = np.full(nsteps, 10.0 / nsteps)
        for mode in ["code", "appA"]:
            t11, t12, t21, t22 = propagate_constant(lx, ly, u, v, K, K, K, dz, mode=mode)
            phi0 = solve_bc(t11, t12, t21, t22, q0, eta, K)
            phi_num = t11 * phi0 + t12 * q0
            errs[mode].append(float(np.abs(phi_num - phi_exact_zm) / np.abs(phi_exact_zm)))
    for mode in ["code", "appA"]:
        ps = [math.log2(errs[mode][i] / errs[mode][i + 1]) for i in range(len(steps_list) - 1)]
        print(f"  {mode:4s}: errs={[f'{e:.3e}' for e in errs[mode]]}  p={[round(p, 2) for p in ps]}")
    print(f"  Ratio code/appA at nsteps=256: {errs['code'][-1]/errs['appA'][-1]:.2f}x")


def section_c_fig3():
    print("\n=== C. Fig. 3 setup (domain=200x100, halo=1000, modes=512x512, nz=256, u=(4,1), u*=0.4, zm=10) ===")
    domain_x, domain_y = 200.0, 100.0
    halo = 1000.0
    nx, ny = 512, 256
    mx, my = 512, 512
    nz = 256
    u, v = 4.0, 1.0
    ustar = 0.4
    zm = 10.0
    kap = 0.4
    K = kap * ustar * zm  # 1.6 m2/s
    absum = math.hypot(u, v)
    z0 = zm * math.exp(-kap * absum / ustar)
    h = 2.0 * zm
    zmx = 2.0 * zm
    bb = zm / (math.exp(-z0 / h) - math.exp(-zm / h))
    aa = bb * math.exp(-z0 / h)
    zetamx = aa - bb * math.exp(-zmx / h)
    dzeta = zm / nz
    zeta = np.arange(0.0, zetamx + dzeta, dzeta)
    z = -h * np.log(-(zeta - aa) / bb)
    dz = np.diff(z)
    # Measurement height index closest to zm
    idx_m = int(np.argmin(np.abs(z - zm)))
    z_m_actual = z[idx_m]
    print(f"  z0={z0:.6f} m, len(z)={len(z)}, idx_m={idx_m}, z[idx_m]={z_m_actual:.6f} m, z[-1]={z[-1]:.6f} m, K={K}")

    # Extended domain
    lx_ext = domain_x + 2.0 * halo  # 2200
    ly_ext = domain_y + 2.0 * halo  # 2100
    # Gaussian point source matching Eq./utils: sig = 4*dx, q0 = exp(-R^2/(2*sig^2)) / (sig*sqrt(2*pi))
    dx = domain_x / nx
    dy = domain_y / ny
    x_grid = np.linspace(0.0, domain_x, nx)
    y_grid = np.linspace(0.0, domain_y, ny)
    src_x, src_y = 10.0, 10.0
    Xg, Yg = np.meshgrid(x_grid, y_grid)
    sig = 4.0 * dx
    q0_src = np.exp(-((Xg - src_x) ** 2 + (Yg - src_y) ** 2) / (2.0 * sig**2)) / sig / math.sqrt(2.0 * math.pi)

    px_pad = int(halo / dx)
    py_pad = int(halo / dy)
    nxe = nx + 2 * px_pad
    nye = ny + 2 * py_pad
    lx_ext = nxe * dx
    ly_ext = nye * dy

    # Exact truncated DFT of padded q0_src (separable 1D DFTs, zero large 2D FFT)
    ix_1d = np.fft.fftfreq(mx, d=1.0 / mx)
    iy_1d = np.fft.fftfreq(my, d=1.0 / my)
    kx_1d = 2.0 * math.pi / lx_ext * ix_1d
    ky_1d = 2.0 * math.pi / ly_ext * iy_1d
    x_pad = (np.arange(nx) + px_pad) * dx
    y_pad = (np.arange(ny) + py_pad) * dy
    ex_fwd = np.exp(-1j * np.outer(kx_1d, x_pad))  # (mx, nx)
    ey_fwd = np.exp(-1j * np.outer(ky_1d, y_pad))  # (my, ny)
    q0_hat = (ey_fwd @ q0_src @ ex_fwd.T) / (nxe * nye)

    KX, KY = np.meshgrid(kx_1d, ky_1d)
    eta = -(K * KX**2 + K * KY**2) - 1j * (u * KX + v * KY)
    sigma = np.sqrt(-eta / K)
    sigma = np.where(sigma.real < 0, -sigma, sigma)
    dz_m = z_m_actual - z0

    msk = np.ones((my, mx), dtype=bool)
    msk[0, 0] = False
    phi_hat_ana = np.zeros_like(q0_hat, dtype=np.complex128)
    q_hat_ana = np.zeros_like(q0_hat, dtype=np.complex128)
    q_hat_ana[0, 0] = q0_hat[0, 0]
    phi_hat_ana[0, 0] = -q0_hat[0, 0] * (1.0 / K) * dz_m
    q_hat_ana[msk] = q0_hat[msk] * np.exp(-sigma[msk] * dz_m)
    phi_hat_ana[msk] = q_hat_ana[msk] / (K * sigma[msk])

    dz_to_m = dz[:idx_m]
    dz_m_to_t = dz[idx_m:]

    def eval_field(phi_hat, q_hat):
        ex_inv = np.exp(1j * np.outer(x_pad, kx_1d))  # (nx, mx)
        ey_inv = np.exp(1j * np.outer(y_pad, ky_1d))  # (ny, my)
        phi = (ey_inv @ phi_hat @ ex_inv.T).real
        q = (ey_inv @ q_hat @ ex_inv.T).real
        return phi, q

    phi_ana, q_ana = eval_field(phi_hat_ana, q_hat_ana)
    max_phi = float(np.max(phi_ana))
    max_q = float(np.max(q_ana))
    print(f"  Analytic peak: phi={max_phi:.4e}, q={max_q:.4e}")

    res = {}
    for mode in ["code", "appA", "ei"]:
        # Propagate z0 -> z_m, then z_m -> z_T (apply radiation BC at z_T = z[-1], matching the paper)
        t11, t12, t21, t22 = propagate_constant(KX, KY, u, v, K, K, K, dz_to_m, mode=mode)
        u11, u12, u21, u22 = propagate_constant(KX, KY, u, v, K, K, K, dz_m_to_t, mode=mode)
        # T_tot = U @ T_m
        s11 = u11 * t11 + u12 * t21
        s12 = u11 * t12 + u12 * t22
        s21 = u21 * t11 + u22 * t21
        s22 = u21 * t12 + u22 * t22
        phi0 = np.zeros_like(q0_hat, dtype=np.complex128)
        denom = s21[msk] - K * sigma[msk] * s11[msk]
        phi0[msk] = -(s22[msk] - K * sigma[msk] * s12[msk]) / denom * q0_hat[msk]
        phi_hat = t11 * phi0 + t12 * q0_hat
        q_hat = t21 * phi0 + t22 * q0_hat
        phi_hat[0, 0] = phi_hat_ana[0, 0]
        q_hat[0, 0] = q_hat_ana[0, 0]
        phi, q = eval_field(phi_hat, q_hat)
        dphi = (phi - phi_ana) / max_phi
        dq = (q - q_ana) / max_q
        res[mode] = (float(dphi.min()), float(dphi.max()), float(np.max(np.abs(dphi))), float(dq.min()), float(dq.max()), float(np.max(np.abs(dq))))
        print(f"  {mode:4s}: dphi=[{dphi.min():+.4e}, {dphi.max():+.4e}] max={np.max(np.abs(dphi)):.4e} | dq=[{dq.min():+.4e}, {dq.max():+.4e}] max={np.max(np.abs(dq)):.4e}")

    print(f"  Reduction factor code/appA: phi={res['code'][2]/res['appA'][2]:.1f}x, q={res['code'][5]/res['appA'][5]:.1f}x")
    print(f"  Contribution (1 - appA/code): phi={(1 - res['appA'][2]/res['code'][2])*100:.2f}%, q={(1 - res['appA'][5]/res['code'][5])*100:.2f}%")


def section_d_shooting():
    print("\n=== D. Single-mode linear shooting cancellation (float64, EI, z0=0.5, zM=10, zT=19.5) ===")
    z0, zm, zt = 0.5, 10.0, 19.5
    K, u, v, ky = 1.6, 0.0, 0.0, 0.0
    for kx in [1.5, 2.0, 3.0, 4.0]:
        eta = -(K * kx**2 + K * ky**2) - 1j * (u * kx + v * ky)
        sigma = np.sqrt(-eta / K)
        if sigma.real < 0:
            sigma = -sigma
        # Exact at zT - z0 = 19.0
        t11, t12, t21, t22 = propagate_constant(np.array(kx), np.array(ky), u, v, K, K, K, np.array([zt - z0]), mode="ei")
        phi0 = solve_bc(t11, t12, t21, t22, 1.0, eta, K)
        # Shoot from z0 to zM
        m11, m12, m21, m22 = propagate_constant(np.array(kx), np.array(ky), u, v, K, K, K, np.array([zm - z0]), mode="ei")
        q_shoot = m21 * phi0 + m22 * 1.0
        q_exact = np.exp(-sigma * (zm - z0))
        rel_err = abs(q_shoot - q_exact) / abs(q_exact)
        print(f"  kx={kx:.1f}: Re(sigma)*(zM-z0)={sigma.real*(zm-z0):.2f}, |q_shoot|={abs(q_shoot):.3e}, |q_exact|={abs(q_exact):.3e}, rel_err={rel_err:.2e}")


def psi_bd(x):
    if x > 0.0:
        return 5.0 * x
    xi = (1.0 - 16.0 * x) ** 0.25
    return -2.0 * math.log(0.5 * (1.0 + xi)) - math.log(0.5 * (1.0 + xi**2)) + 2.0 * math.atan(xi) - 0.5 * math.pi


def section_e_most():
    print("\n=== E. Eq. (30) missing -psi_m(z0/L) (zm=10, z0=0.5, |u_m|=5, kappa=0.4) ===")
    zm, z0, um, kap = 10.0, 0.5, 5.0, 0.4
    for L in [-10.0, 10.0]:
        pm_zm = psi_bd(zm / L)
        pm_z0 = psi_bd(z0 / L)
        ustar_eq30 = um * kap / (math.log(zm / z0) + pm_zm)
        ustar_corr = um * kap / (math.log(zm / z0) + pm_zm - pm_z0)
        u_at_z0 = ustar_eq30 / kap * pm_z0
        print(f"  L={L:+.0f}: psi(z0/L)={pm_z0:+.5f}, u*_eq30={ustar_eq30:.5f}, u*_corr={ustar_corr:.5f} (diff={(ustar_eq30/ustar_corr - 1)*100:+.2f}%), u(z0)={u_at_z0:.3f} m/s")
        if L < 0:
            # Find zero crossing of ln(z/z0) + psi(z/L) = 0 by bisection
            lo, hi = z0, 2.0
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if math.log(mid / z0) + psi_bd(mid / L) < 0:
                    lo = mid
                else:
                    hi = mid
            print(f"    wind reversal interval: [{z0:.4f}, {0.5*(lo+hi):.4f}] m")


def section_f_variable_order():
    print("\n=== F. Neutral MOST variable-coefficient convergence (mu=(0.1, 0.05), zm=10, z0=0.5, u=(4,1)) ===")
    zm, z0, um, vm, kap = 10.0, 0.5, 4.0, 1.0, 0.4
    absum = math.hypot(um, vm)
    ustar = absum * kap / math.log(zm / z0)
    lx, ly = np.array(0.1), np.array(0.05)

    def build_prof(nsteps):
        z = np.linspace(z0, zm, nsteps + 1)
        dz = np.diff(z)
        absu = ustar / kap * np.log(z / z0)
        u = um / absum * absu
        v = vm / absum * absu
        K = kap * ustar * z
        return u, v, K, dz

    # High-res midpoint EI reference
    ur, vr, Kr, dzr = build_prof(4096)
    t11r, t12r, t21r, t22r = propagate_variable(lx, ly, ur, vr, Kr, dzr, mode="ei", midpoint=True)
    # Propagate fixed initial state (phi0=1, q0=1) to isolate propagator order
    phi_ref = t11r + t12r
    ns = [16, 32, 64, 128, 256]
    for label, mode, mid in [("code left", "code", False), ("EI left", "ei", False), ("EI midpoint", "ei", True)]:
        errs = []
        for n in ns:
            u, v, K, dz = build_prof(n)
            t11, t12, _, _ = propagate_variable(lx, ly, u, v, K, dz, mode=mode, midpoint=mid)
            errs.append(float(np.abs((t11 + t12) - phi_ref) / np.abs(phi_ref)))
        ps = [math.log2(errs[i] / errs[i + 1]) for i in range(len(ns) - 1)]
        print(f"  {label:12s}: p={[round(p, 2) for p in ps]}")


if __name__ == "__main__":
    section_a_exact_fraction()
    section_b_order()
    section_c_fig3()
    section_d_shooting()
    section_e_most()
    section_f_variable_order()
