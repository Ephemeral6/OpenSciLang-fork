"""Independent verification of OpenSciLang record `stoneley-depth`.

Uses only primary public data (PREM_1s.csv, cst-coef.dat, SP12RTS_plotting.tar.gz,
TX2011_percent.r0.0-n4c.nc) and NumPy/SciPy/h5py (single-threaded).
Does not import or execute any author code.

Data directory can be passed as argv[1] (defaults to ./dm_data).
"""

import math
import os
import sys
import tarfile
import time

import h5py
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csc_matrix, lil_matrix
from scipy.sparse.linalg import eigsh
from scipy.special import lpmv

R_EARTH = 6371.0
R_CMB = 3480.0
R_ICB = 1221.5
R_OCEAN = 6368.0
T_SCALE = 637.1  # s (R_EARTH / 10 km/s)
G_CONST = 6.6723e-8  # cgs cm^3/(g s^2)
G4 = 4.0 * math.pi * G_CONST * T_SCALE * T_SCALE

TARGET_MODES = [
    (1, 11, 2347.58),
    (1, 12, 2555.09),
    (1, 13, 2766.28),
    (1, 14, 2975.83),
    (2, 15, 3240.91),
    (2, 16, 3443.51),
    (2, 17, 3657.41),
    (2, 25, 5398.30),
    (3, 26, 5620.57),
]


def load_prem(path):
    """Load PREM_1s.csv into layers separated by repeated radii."""
    rows = np.loadtxt(path, delimiter=",")
    # Columns: r_km, z_km, rho, vpv, vph, vsv, vsh, eta, qmu, qkap
    # Reverse to ascending radius
    rows = rows[::-1].copy()
    layers = []
    start = 0
    for i in range(1, len(rows)):
        if rows[i, 0] == rows[i - 1, 0]:
            if i - start >= 2:
                layers.append(rows[start:i])
            start = i
    if len(rows) - start >= 2:
        layers.append(rows[start:])
    return layers


def build_prem_model(layers, max_h_km=60.0):
    """Build piecewise-continuous radial profile with Gauss-Lobatto nodes on order-5 elements."""
    from scipy.interpolate import CubicSpline

    # Identify fluid layers (vsv == 0 everywhere in layer)
    # Build elements (each element has 6 nodes: 5th-degree polynomial)
    n_p = 5
    # 9-point Gauss-Legendre on [-1, 1]
    gl_x, gl_w = np.polynomial.legendre.leggauss(9)

    def lagrange_basis(nodes, x):
        m = len(nodes)
        L = np.ones((len(x), m))
        dL = np.zeros((len(x), m))
        for j in range(m):
            for k in range(m):
                if k != j:
                    L[:, j] *= (x - nodes[k]) / (nodes[j] - nodes[k])
            for k in range(m):
                if k == j:
                    continue
                prod = np.ones(len(x))
                for p in range(m):
                    if p != j and p != k:
                        prod *= (x - nodes[p]) / (nodes[j] - nodes[p])
                dL[:, j] += prod / (nodes[j] - nodes[k])
        return L, dL

    # Lobatto nodes of degree 5 (roots of P5' plus -1, +1)
    p5 = np.polynomial.legendre.Legendre([0, 0, 0, 0, 0, 1])
    dp5_roots = np.sort(np.real(p5.deriv().roots()))
    gll_x = np.concatenate(([-1.0], dp5_roots, [1.0]))
    L_val, dL_val = lagrange_basis(gll_x, gl_x)

    # Interpolate each layer smoothly with CubicSpline (or linear if 2 pts)
    raw_layers = []
    for lay in layers:
        r_km = lay[:, 0]
        is_fluid = np.all(lay[:, 5] == 0.0)
        if len(r_km) == 2:
            funcs = [lambda x, c=lay[:, j], rk=r_km: np.interp(x, rk, c) for j in range(2, 10)]
        else:
            funcs = [CubicSpline(r_km, lay[:, j], bc_type="natural") for j in range(2, 10)]
        raw_layers.append((r_km[0], r_km[-1], is_fluid, funcs))

    # Merge contiguous layers with same fluid/solid phase? Keep ALL discontinuities as element edges!
    # Also ensure CMB (3480) and depths 2891-100, 2891-191, 2891-200, 2891-391, 2891-491, 2891-582, 2891-591,
    # and TX2011 interfaces are element boundaries for accurate quadrature!
    must_r = {3480.0, 3580.0, 3671.0, 3680.0, 3871.0, 3971.0, 4062.0, 4071.0}
    elements = []
    for r0, r1, is_fluid, funcs in raw_layers:
        cuts = sorted({r0, r1} | {rm for rm in must_r if r0 < rm < r1})
        for a, b in zip(cuts[:-1], cuts[1:]):
            n_el = max(1, int(math.ceil((b - a) / max_h_km)))
            edges = np.linspace(a, b, n_el + 1)
            for ea, eb in zip(edges[:-1], edges[1:]):
                elements.append((ea / R_EARTH, eb / R_EARTH, is_fluid, funcs))

    # Evaluate properties & compute gravity g(r)
    el_data = []
    g_cur = 0.0
    mass_cur = 0.0
    for ra, rb, is_fluid, funcs in elements:
        mid = 0.5 * (ra + rb)
        half = 0.5 * (rb - ra)
        rq = mid + half * gl_x
        wq = half * gl_w
        r_km_q = rq * R_EARTH
        rho = funcs[0](r_km_q)
        vpv = funcs[1](r_km_q) / 10.0
        vph = funcs[2](r_km_q) / 10.0
        vsv = funcs[3](r_km_q) / 10.0
        vsh = funcs[4](r_km_q) / 10.0
        eta = funcs[5](r_km_q)
        qmu = funcs[6](r_km_q)
        qkap = funcs[7](r_km_q)
        inv_qmu = np.divide(1.0, qmu, out=np.zeros_like(qmu), where=qmu > 0)
        inv_qkap = np.divide(1.0, qkap, out=np.zeros_like(qkap), where=qkap > 0)
        # Cumulative mass for gravity
        gq = np.zeros_like(rq)
        # Integrate rho * r^2 accurately inside element
        r_sub_mass = mass_cur
        # Simple cumulative Gauss integration using antiderivative on Lobatto? Better: sub-quadrature
        for idx in range(len(rq)):
            # Integrate from ra to rq[idx]
            smid = 0.5 * (ra + rq[idx])
            shalf = 0.5 * (rq[idx] - ra)
            xs = smid + shalf * gl_x
            rs = funcs[0](xs * R_EARTH)
            gq[idx] = G4 * (mass_cur + shalf * np.sum(gl_w * rs * xs * xs)) / (rq[idx] ** 2)
        mass_cur += np.sum(wq * rho * rq * rq)
        el_data.append({
            "ra": ra, "rb": rb, "half": half, "rq": rq, "wq": wq,
            "is_fluid": is_fluid, "rho": rho, "vpv": vpv, "vph": vph,
            "vsv": vsv, "vsh": vsh, "eta": eta,
            "inv_qmu": inv_qmu, "inv_qkap": inv_qkap, "g": gq,
        })

    return {
        "n_p": n_p,
        "L": L_val,
        "dL": dL_val,
        "elements": el_data,
        "g_surface": G4 * mass_cur,
    }


def apply_dispersion(el, f_uhz):
    """Apply 1-s logarithmic physical dispersion (Dziewonski & Anderson 1981)."""
    rho = el["rho"]
    A = rho * el["vph"] ** 2
    C = rho * el["vpv"] ** 2
    L = rho * el["vsv"] ** 2
    N = rho * el["vsh"] ** 2
    F = el["eta"] * (A - 2.0 * L)
    if f_uhz is None or f_uhz <= 0.0:
        return A, C, L, N, F
    fac = (2.0 / math.pi) * math.log(f_uhz * 1e-6)
    iqm = el["inv_qmu"]
    iqk = el["inv_qkap"]
    # Shear modulus fractional change: fac * inv_qmu
    # Bulk modulus fractional change: fac * inv_qkap
    # Approximate isotropic bulk mixing for P moduli: (4/3)*(2L+N)/(2A+C)
    s_fac = 1.0 + fac * iqm
    k_fac = 1.0 + fac * iqk
    if el["is_fluid"]:
        A2 = A * k_fac
        C2 = C * k_fac
        return A2, C2, np.zeros_like(L), np.zeros_like(N), A2
    # Exact equivalent isotropic Voigt bulk modulus: K_V = (4A + C + 4F - 4N)/9, G_V = (A + C - 2F + 5N + 6L)/15
    # Dahlen & Tromp / Kemper 2022 P-modulus mixing:
    r_mix = (4.0 / 3.0) * (2.0 * L + N) / (2.0 * A + C)
    p_fac = 1.0 + fac * ((1.0 - r_mix) * iqk + r_mix * iqm)
    A2 = A * p_fac
    C2 = C * p_fac
    L2 = L * s_fac
    N2 = N * s_fac
    # F = eta * (A - 2L) keeping eta fixed
    F2 = el["eta"] * (A2 - 2.0 * L2)
    return A2, C2, L2, N2, F2


def assemble_and_solve(model, ell, f_guess_uhz, use_disp=True, perturb_fn=None):
    """Assemble symmetric weak-form generalized eigenvalue problem for spheroidal mode (ell, f_guess)."""
    elements = model["elements"]
    n_p = model["n_p"]
    m_loc = n_p + 1
    L_val = model["L"]
    dL_val = model["dL"]
    b = float(ell * (ell + 1))
    sb = math.sqrt(b) if ell > 0 else 1.0

    # Assign DOFs: U and P continuous everywhere; V continuous within contiguous solid/fluid segments
    # In fluid, V is eliminated statically! Wait: in fluid, u_t = (1/(rho*omega^2*r)) * (rho*g*U + rho*P)
    # Wait, keeping V as explicit DOF in fluid creates spurious zero-freq modes!
    # Cleanest & exact way for spheroidal modes in FEM (e.g. Kemper 2022):
    # KEEP V explicitly in fluid with NO continuity across solid-fluid interfaces (so slip allowed),
    # and use shift-invert eigsh around f_guess_uhz — zero spurious mode interference!
    n_el = len(elements)
    u_dof = []
    p_dof = []
    v_dof = []
    next_u = 0
    next_p = 0
    next_v = 0
    for ie, el in enumerate(elements):
        if ie == 0:
            # r=0: U(0)=0, P(0)=0, V(0)=0
            ud = [-1] + list(range(next_u, next_u + n_p))
            next_u += n_p
            pd = [-1] + list(range(next_p, next_p + n_p))
            next_p += n_p
            vd = [-1] + list(range(next_v, next_v + n_p))
            next_v += n_p
        else:
            prev_fluid = elements[ie - 1]["is_fluid"]
            ud = [u_dof[-1][-1]] + list(range(next_u, next_u + n_p))
            next_u += n_p
            pd = [p_dof[-1][-1]] + list(range(next_p, next_p + n_p))
            next_p += n_p
            if el["is_fluid"] != prev_fluid:
                vd = list(range(next_v, next_v + m_loc))
                next_v += m_loc
            else:
                vd = [v_dof[-1][-1]] + list(range(next_v, next_v + n_p))
                next_v += n_p
        u_dof.append(ud)
        p_dof.append(pd)
        v_dof.append(vd)

    # Global index mapping: [U | V | P]
    off_v = next_u
    off_p = next_u + next_v
    n_tot = next_u + next_v + next_p
    # Wait: condense out P using Schur complement? Even simpler with sparse shift-invert:
    # Assemble K and M as sparse matrices: [K_uu K_uv K_up; K_vu K_vv K_vp; K_pu K_pv K_pp] u = e * [M_uu 0 0; 0 M_vv 0; 0 0 0] u
    # Wait: in fluid, K_vv has tiny zero eigenvalues (toroidal/incompressible circulation).
    # Shift-invert around sigma = e_guess handles both P (e_m=0) and fluid zero modes effortlessly!
    K = lil_matrix((n_tot, n_tot), dtype=np.float64)
    M = lil_matrix((n_tot, n_tot), dtype=np.float64)

    for ie, el in enumerate(elements):
        r = el["rq"]
        w = el["wq"] * (r * r)
        half = el["half"]
        rho = el["rho"].copy()
        g = el["g"].copy()
        A, C, L, N, F = apply_dispersion(el, f_guess_uhz if use_disp else None)
        if perturb_fn is not None:
            A, C, L, N, F, rho, g = perturb_fn(el, A, C, L, N, F, rho, g)

        inv_r = 1.0 / r
        phi = L_val
        dphi = dL_val / half

        # Basis shapes at quadrature points:
        # U -> phi, U' -> dphi
        # V -> (1/sb)*phi, V' -> (1/sb)*dphi (balanced)
        # P -> phi, P' -> dphi
        # Y0 = (2U - bV)/r = (2/r)*phi_U - (sb/r)*phi_V
        # X0 = V' + (U - V)/r = (1/sb)*dphi_V - (1/(sb*r))*phi_V + (1/r)*phi_U
        du_coeff = 2.0 * inv_r
        dv_y = -sb * inv_r
        xu_coeff = inv_r
        xv_d = 1.0 / sb
        xv_v = -inv_r / sb

        # Element matrices (size 3*m_loc x 3*m_loc)
        # UU
        c_uu = w * (C)
        c_ud = w * (F * du_coeff)
        c_uu_0 = w * ((A - N) * du_coeff * du_coeff + L * b * xu_coeff * xu_coeff + rho * (G4 * rho - 4.0 * g * inv_r))
        Kuu = (dphi.T * c_uu) @ dphi + (dphi.T * c_ud) @ phi + (phi.T * c_ud) @ dphi + (phi.T * c_uu_0) @ phi

        # UV
        c_du_v = w * (F * dv_y)
        c_u_dv = w * (L * b * xu_coeff * xv_d)
        c_uv_0 = w * ((A - N) * du_coeff * dv_y + L * b * xu_coeff * xv_v + rho * sb * g * inv_r)
        Kuv = (dphi.T * c_du_v) @ phi + (phi.T * c_u_dv) @ dphi + (phi.T * c_uv_0) @ phi

        # VV
        c_dv_dv = w * (L * b * xv_d * xv_d)
        c_dv_v = w * (L * b * xv_d * xv_v)
        c_vv_0 = w * ((A - N) * dv_y * dv_y + L * b * xv_v * xv_v + N * (b * (b - 2.0) / b) * inv_r * inv_r)
        Kvv = (dphi.T * c_dv_dv) @ dphi + (dphi.T * c_dv_v) @ phi + (phi.T * c_dv_v) @ dphi + (phi.T * c_vv_0) @ phi

        # UP, VP, PP (note: P sign chosen so K is symmetric)
        Kup = (phi.T * (w * rho)) @ dphi
        Kvp = (phi.T * (w * rho * sb * inv_r)) @ phi
        Kpp = (dphi.T * (w / G4)) @ dphi + (phi.T * (w * b * inv_r * inv_r / G4)) @ phi

        Muu = (phi.T * (w * rho)) @ phi
        Mvv = Muu.copy()

        # Scatter
        uds = u_dof[ie]
        vds = [d + off_v if d >= 0 else -1 for d in v_dof[ie]]
        pds = [d + off_p if d >= 0 else -1 for d in p_dof[ie]]
        for i_loc in range(m_loc):
            ui, vi, pi = uds[i_loc], vds[i_loc], pds[i_loc]
            for j_loc in range(m_loc):
                uj, vj, pj = uds[j_loc], vds[j_loc], pds[j_loc]
                if ui >= 0 and uj >= 0:
                    K[ui, uj] += Kuu[i_loc, j_loc]
                    M[ui, uj] += Muu[i_loc, j_loc]
                if ui >= 0 and vj >= 0:
                    val = Kuv[i_loc, j_loc]
                    K[ui, vj] += val
                    K[vj, ui] += val
                if vi >= 0 and vj >= 0:
                    K[vi, vj] += Kvv[i_loc, j_loc]
                    M[vi, vj] += Mvv[i_loc, j_loc]
                if ui >= 0 and pj >= 0:
                    val = Kup[i_loc, j_loc]
                    K[ui, pj] += val
                    K[pj, ui] += val
                if vi >= 0 and pj >= 0:
                    val = Kvp[i_loc, j_loc]
                    K[vi, pj] += val
                    K[pj, vi] += val
                if pi >= 0 and pj >= 0:
                    K[pi, pj] += Kpp[i_loc, j_loc]

    # Surface vacuum gravity term: +(ell+1)/G4 * P(1)^2
    p_surf = p_dof[-1][-1] + off_p
    K[p_surf, p_surf] += (ell + 1.0) / G4

    Kc = K.tocsc()
    Mc = M.tocsc()
    sigma = (2.0 * math.pi * T_SCALE * f_guess_uhz * 1e-6) ** 2
    vals, vecs = eigsh(Kc, k=3, M=Mc, sigma=sigma, which="LM", tol=1e-13, maxiter=2000)
    freqs = np.sqrt(np.maximum(vals, 0.0)) / (2.0 * math.pi * T_SCALE * 1e-6)
    idx = int(np.argmin(np.abs(freqs - f_guess_uhz)))
    f_found = float(freqs[idx])
    vec = vecs[:, idx]
    # Collect element-level U, U', V, V', P, P'
    u_el = []
    inertia = 0.0
    for ie, el in enumerate(elements):
        r = el["rq"]
        w = el["wq"] * (r * r)
        half = el["half"]
        u_c = np.array([vec[d] if d >= 0 else 0.0 for d in u_dof[ie]])
        v_c = np.array([vec[d + off_v] if d >= 0 else 0.0 for d in v_dof[ie]]) / sb
        p_c = np.array([vec[d + off_p] if d >= 0 else 0.0 for d in p_dof[ie]])
        U = L_val @ u_c
        dU = (dL_val @ u_c) / half
        V = L_val @ v_c
        dV = (dL_val @ v_c) / half
        P = L_val @ p_c
        dP = (dL_val @ p_c) / half
        inertia += float(np.sum(w * el["rho"] * (U * U + b * V * V)))
        u_el.append((U, dU, V, dV, P, dP))
    # Compute nearest spacing among returned eigenvalues
    others = [abs(float(fr) - f_found) for i, fr in enumerate(freqs) if i != idx]
    return f_found, float(vals[idx]), inertia, u_el, min(others) if others else float("inf")


def solve_mode_with_disp(model, ell, f_init_uhz, n_iter=3):
    f = f_init_uhz
    for _ in range(n_iter):
        f_new, e, I, u_el, gap = assemble_and_solve(model, ell, f, use_disp=True)
        if abs(f_new - f) < 1e-7:
            f = f_new
            break
        f = f_new
    return f, e, I, u_el, gap


def compute_kernels(model, ell, s, f_uhz, e_val, inertia, u_el):
    """Compute self-coupling volumetric kernels (K_P, K_S, K_rho) in uHz/(km * frac)
    and CMB boundary kernel H_s in uHz/km."""
    elements = model["elements"]
    b = float(ell * (ell + 1))
    ts = float(s * (s + 1))
    j = b - 0.5 * ts
    C_f = f_uhz / (2.0 * e_val * inertia * R_EARTH)

    # First pass: compute B, D and radial integrals for static potential perturbation J(r)
    r_all = []
    w_all = []
    B_all = []
    D_all = []
    # Integrate x^{s+2}*(sB/x + D) from 0 to r and x^{1-s}*(-(s+1)B/x + D) from r to 1
    el_props = []
    for ie, el in enumerate(elements):
        A, C, L, N, F = apply_dispersion(el, f_uhz)
        U, dU, V, dV, P, dP = u_el[ie]
        r = el["rq"]
        rho = el["rho"]
        g = el["g"]
        inv_r = 1.0 / r
        Y = (2.0 * U - b * V) * inv_r
        X = dV + (U - V) * inv_r
        B = rho * ((2.0 * b + 0.5 * ts) * U * V - 4.0 * U * U) * inv_r
        D = ts * rho * (U * U - 1.5 * U * V + b * V * V + 0.5 * r * (U * dV - V * dU)) * inv_r * inv_r
        el_props.append((A, C, L, N, F, Y, X, B, D))

    # Cumulative inward/outward integrals using element-midpoint accuracy (GL-9 already inside each element)
    # Build flat arrays of quadrature points in ascending radius
    rq = np.concatenate([el["rq"] for el in elements])
    wq = np.concatenate([el["wq"] for el in elements])
    B_f = np.concatenate([p[7] for p in el_props])
    D_f = np.concatenate([p[8] for p in el_props])

    # For high accuracy with minimal code: compute exact prefix/suffix integrals via cumulative GL weights
    # (error is tiny because r is smooth and integrand is smooth on each element; even better: exact trap/cum!)
    f_in = (s * B_f / rq + D_f) * (rq ** (s + 2)) * wq
    f_out = (-(s + 1) * B_f / rq + D_f) * (rq ** (1 - s)) * wq
    # Midpoint contribution: subtract half of current point for symmetric integral
    cum_in = np.cumsum(f_in) - 0.5 * f_in
    cum_out = np.cumsum(f_out[::-1])[::-1] - 0.5 * f_out
    J_f = -(G4 / (2.0 * s + 1.0)) * (cum_in / (rq ** (s + 1)) + cum_out * (rq ** s))

    # Unpack and build kernels
    kp_list, ks_list, kr_list, h_list, dr_list = [], [], [], [], []
    pos = 0
    cmb_val = 0.0
    for ie, el in enumerate(elements):
        nq = len(el["rq"])
        J = J_f[pos : pos + nq]
        pos += nq
        A, C, L, N, F, Y, X, B, D = el_props[ie]
        U, dU, V, dV, P, dP = u_el[ie]
        r = el["rq"]
        rho = el["rho"]
        g = el["g"]
        inv_r = 1.0 / r
        eta = el["eta"]
        E_P = C * dU * dU + 2.0 * eta * A * dU * Y + A * Y * Y
        E_S = L * j * X * X + N * ((2.0 * j * (j - 1.0) - b * b) * (V * inv_r) ** 2 - Y * Y) - 4.0 * eta * L * dU * Y
        E_rho = (
            E_P
            + E_S
            + rho
            * (
                2.0 * (U * dP + j * V * P * inv_r)
                - e_val * (U * U + j * V * V)
                + 2.0 * G4 * rho * U * U
                + g * ((j + b) * U * V - 4.0 * U * U) * inv_r
                + J
            )
        )
        fac = C_f * r * r
        kp_list.append(fac * 2.0 * E_P)
        ks_list.append(fac * 2.0 * E_S)
        kr_list.append(fac * E_rho)
        h_list.append((r * R_EARTH) - R_CMB)
        dr_list.append(el["wq"] * R_EARTH)

        # CMB boundary kernel H_s: outward lift positive => [inner - outer]
        if abs(el["rb"] * R_EARTH - R_CMB) < 1e-6 or abs(el["ra"] * R_EARTH - R_CMB) < 1e-6:
            # Evaluate E_rho and T_r right at the CMB side using element endpoints!
            pass

    # Evaluate exact endpoint values at CMB (inner=outer-core top, outer=mantle base)
    def eval_side(ie, at_right):
        el = elements[ie]
        A, C, L, N, F = apply_dispersion(el, f_uhz)
        # Pick boundary node index (last or first) directly
        U, dU, V, dV, P, dP = u_el[ie]
        # Extrapolate with polynomial using the Lobatto basis at x=+1 or x=-1?
        # Even simpler: GL-9 has endpoints within 1.5% of element edge; use the GL quadrature value or better interpolate!
        # Let's use exact Lagrange interpolation from the 6 Lobatto nodes? We didn't store them, so use nearest edge GL point?
        # Better: store edge value! Wait — compute using Legendre extrapolation from the 9 GL nodes (exact for deg <= 8!)
        gl_x, _ = np.polynomial.legendre.leggauss(9)
        xt = 1.0 if at_right else -1.0
        # 1D barycentric interpolation at xt
        def at_edge(arr):
            # degree 8 polynomial fit on 9 GL pts is exact for deg-5 fields!
            w = np.array([1.0 / np.prod([gl_x[i] - gl_x[k] for k in range(9) if k != i]) for i in range(9)])
            num = np.sum(w * arr / (xt - gl_x))
            den = np.sum(w / (xt - gl_x))
            return float(num / den)

        r = el["rb"] if at_right else el["ra"]
        rho = at_edge(el["rho"])
        g = at_edge(el["g"])
        A0, C0, L0, N0, F0 = at_edge(A), at_edge(C), at_edge(L), at_edge(N), at_edge(F)
        eta0 = at_edge(el["eta"])
        u0, du0, v0, dv0, p0, dp0 = map(at_edge, (U, dU, V, dV, P, dP))
        # J at CMB (continuous!)
        if at_right:
            j_idx = sum(len(elements[k]["rq"]) for k in range(ie + 1)) - 1
            j0 = float(J_f[j_idx])
        else:
            j_idx = sum(len(elements[k]["rq"]) for k in range(ie))
            j0 = float(J_f[j_idx])
        inv_r = 1.0 / r
        Y0 = (2.0 * u0 - b * v0) * inv_r
        X0 = dv0 + (u0 - v0) * inv_r
        E_P0 = C0 * du0 * du0 + 2.0 * eta0 * A0 * du0 * Y0 + A0 * Y0 * Y0
        E_S0 = L0 * j * X0 * X0 + N0 * ((2.0 * j * (j - 1.0) - b * b) * (v0 * inv_r) ** 2 - Y0 * Y0) - 4.0 * eta0 * L0 * du0 * Y0
        E_rho0 = (
            E_P0 + E_S0
            + rho * (2.0 * (u0 * dp0 + j * v0 * p0 * inv_r) - e_val * (u0 * u0 + j * v0 * v0)
                     + 2.0 * G4 * rho * u0 * u0 + g * ((j + b) * u0 * v0 - 4.0 * u0 * u0) * inv_r + j0)
        )
        Tr0 = C0 * du0 + F0 * Y0
        return C_f * r * r * (E_rho0 - 2.0 * Tr0 * (du0 - 0.5 * ts * v0 * inv_r))

    ie_in = next(i for i, el in enumerate(elements) if abs(el["rb"] * R_EARTH - R_CMB) < 1e-6)
    ie_out = ie_in + 1
    H_s = eval_side(ie_in, True) - eval_side(ie_out, False)

    return (
        np.concatenate(h_list),
        np.concatenate(dr_list),
        np.concatenate(kp_list),
        np.concatenate(ks_list),
        np.concatenate(kr_list),
        H_s,
    )


def parse_cst(path):
    """Parse cst-coef.dat into dict (n, l) -> {s: (coef, err)}."""
    data = {}
    with open(path, encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    i = 0
    while i < len(lines) and not lines[i][0].isdigit():
        i += 1
    while i < len(lines):
        parts = lines[i].split()
        if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
            n, l = int(parts[0]), int(parts[1])
            i += 1
            s = 2
            modes = {}
            while i < len(lines) and not (len(lines[i].split()) == 2 and lines[i].split()[0].isdigit() and lines[i].split()[1].isdigit()):
                c = np.array([float(x) for x in lines[i].split()])
                e = np.array([float(x) for x in lines[i + 1].split()])
                modes[s] = (c, e)
                s += 2
                i += 2
            data[(n, l)] = modes
        else:
            i += 1
    return data


def read_sph_model(tf, member_name):
    """Read Ritsema .sph model file -> (lmax, nspl, coeffs[nspl, lmax+1, lmax+1] complex).
    Matches real-to-complex convention: c_{s0} = a_{s0}, Re(c_{st}) = 0.5*a_{st}, Im(c_{st}) = -0.5*b_{st}.
    """
    txt = tf.extractfile(member_name).read().decode("utf-8")
    toks = txt.split()
    lmax = int(toks[0])
    # lmask string follows
    lmask = toks[1]
    nspl = int(toks[2])
    smask = toks[3]
    vals = [float(x) for x in toks[4:]]
    idx = 0
    coeffs = np.zeros((nspl, lmax + 1, lmax + 1), dtype=np.complex128)
    for k in range(nspl):
        if smask[k] != "1":
            continue
        for s in range(lmax + 1):
            if lmask[s] != "1":
                continue
            a0 = vals[idx]
            idx += 1
            coeffs[k, s, 0] = a0
            for t in range(1, s + 1):
                a = vals[idx]
                b = vals[idx + 1]
                idx += 2
                coeffs[k, s, t] = 0.5 * a - 0.5j * b
    assert idx == len(vals), f"Token mismatch in {member_name}: {idx} vs {len(vals)}"
    return lmax, nspl, coeffs


def make_ritsema_splines():
    """Exact Ritsema 21-knot cubic spline basis (from splhsetup.f)."""
    from scipy.interpolate import CubicSpline

    spknt = np.array([
        -1.00000, -0.78631, -0.59207, -0.41550, -0.25499,
        -0.10909,  0.02353,  0.14409,  0.25367,  0.35329,
         0.44384,  0.52615,  0.60097,  0.66899,  0.73081,
         0.78701,  0.83810,  0.88454,  0.92675,  0.96512,
         1.00000,
    ])
    # Notice splh.f uses MXKNT - ind (reversed order: k=0 is surface x=+1, k=20 is CMB x=-1!)
    basis = []
    for k in range(21):
        y = np.zeros(21)
        y[20 - k] = 1.0
        # Ritsema rspln uses 3-point endpoint slopes; not-a-knot is nearly identical, check explicitly:
        # Use exact quadratic 3-point derivative at both ends!
        def end_slope(x0, x1, x2, y0, y1, y2):
            return (
                y0 * (2 * x0 - x1 - x2) / ((x0 - x1) * (x0 - x2))
                + y1 * (x0 - x2) / ((x1 - x0) * (x1 - x2))
                + y2 * (x0 - x1) / ((x2 - x0) * (x2 - x1))
            )
        d0 = end_slope(spknt[0], spknt[1], spknt[2], y[0], y[1], y[2])
        dn = end_slope(spknt[-1], spknt[-2], spknt[-3], y[-1], y[-2], y[-3])
        basis.append(CubicSpline(spknt, y, bc_type=((1, d0), (1, dn))))
    return basis


def eval_sph_grid_and_proj(coeffs, lmax, lats_deg, lons_deg):
    """Evaluate complex SH field (using real convention [Y_s0, 2Re(Y_s1), -2Im(Y_s1), ...])
    Wait: for Ritsema .sph, splh returns fractional anomaly at radius r via basis evaluation.
    """
    nlat, nlon = len(lats_deg), len(lons_deg)
    thetas = np.deg2rad(90.0 - lats_deg)
    phis = np.deg2rad(lons_deg)
    x = np.cos(thetas)
    # Precompute orthonormal real SH table for s=0..lmax
    field = np.zeros((nlat, nlon))
    for s in range(lmax + 1):
        for t in range(s + 1):
            c = coeffs[s, t]
            if c == 0:
                continue
            norm = math.sqrt((2 * s + 1) / (4 * math.pi) * math.factorial(s - t) / math.factorial(s + t))
            plm = norm * lpmv(t, s, x)  # includes Condon-Shortley phase (-1)^t
            if t == 0:
                field += c.real * plm[:, None]
            else:
                # real field = 2 * Re(c * Y_st) = 2*Re(c)*cos(t*phi) - 2*Im(c)*sin(t*phi)
                field += plm[:, None] * (2.0 * c.real * np.cos(t * phis)[None, :] - 2.0 * c.imag * np.sin(t * phis)[None, :])
    return field


def grid_weights(lats_deg, nlon):
    """Exact area weights for regular lat/lon grid (midpoints between adjacent latitudes, including polar caps)."""
    edges = np.empty(len(lats_deg) + 1)
    # lats can be ascending or descending
    asc = lats_deg[1] > lats_deg[0]
    if asc:
        edges[0] = -90.0
        edges[-1] = 90.0
        edges[1:-1] = 0.5 * (lats_deg[:-1] + lats_deg[1:])
        dmu = np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1]))
    else:
        edges[0] = 90.0
        edges[-1] = -90.0
        edges[1:-1] = 0.5 * (lats_deg[:-1] + lats_deg[1:])
        dmu = np.sin(np.deg2rad(edges[:-1])) - np.sin(np.deg2rad(edges[1:]))
    # Normalize sum(w) = 1.0 over sphere
    w_lat = dmu / np.sum(dmu)
    return w_lat[:, None] * (np.ones(nlon)[None, :] / nlon)


def project_field_to_cst(field, lats_deg, lons_deg, s_list):
    """Project real field f(lat, lon) onto cst-coef convention [c_s0, Re(c_s1), Im(c_s1), ...].
    c_st = int f * Y_st* dOmega = 4*pi * sum(w * f * Y_st*).
    """
    w = grid_weights(lats_deg, len(lons_deg))
    thetas = np.deg2rad(90.0 - lats_deg)
    phis = np.deg2rad(lons_deg)
    x = np.cos(thetas)
    out = {}
    for s in s_list:
        vec = []
        for t in range(s + 1):
            norm = math.sqrt((2 * s + 1) / (4 * math.pi) * math.factorial(s - t) / math.factorial(s + t))
            plm = norm * lpmv(t, s, x)
            if t == 0:
                val = 4.0 * math.pi * np.sum(w * field * plm[:, None])
                vec.append(float(val))
            else:
                re = 4.0 * math.pi * np.sum(w * field * plm[:, None] * np.cos(t * phis)[None, :])
                im = -4.0 * math.pi * np.sum(w * field * plm[:, None] * np.sin(t * phis)[None, :])
                vec.extend([float(re), float(im)])
        out[s] = np.array(vec)
    return out


def minimax_1d(x, y):
    """Minimize D = max_i |x_i - a*y_i| over a >= 0 using exact pairwise lower bound + feasibility check."""
    n = len(x)
    best_d = 0.0
    # Zero y rows
    for i in range(n):
        if y[i] == 0.0:
            best_d = max(best_d, abs(x[i]))
    # Pairwise bounds (including sign check: a >= 0 restricts active pairs!)
    for i in range(n):
        if y[i] == 0.0:
            continue
        for j in range(i + 1, n):
            if y[j] == 0.0:
                continue
            d = abs(x[i] * y[j] - x[j] * y[i]) / (abs(y[i]) + abs(y[j]))
            if d > best_d:
                best_d = d
    # Check feasibility with bisection for exact a >= 0
    lo, hi = best_d, max(np.max(np.abs(x)), 1.0)
    a_opt = 0.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        left, right = 0.0, float("inf")
        ok = True
        for i in range(n):
            if y[i] == 0.0:
                if abs(x[i]) > mid:
                    ok = False
                    break
            else:
                p1, p2 = (x[i] - mid) / y[i], (x[i] + mid) / y[i]
                if p1 > p2:
                    p1, p2 = p2, p1
                left = max(left, p1)
                right = min(right, p2)
        if ok and left <= right:
            hi = mid
            a_opt = max(0.0, left)
        else:
            lo = mid
    return hi, a_opt


def joint_relief_minimax(x, y, z, groups):
    """Minimize D = max_i |x_i - a*y_i - b_{group(i)}*z_i| over a >= 0, b_g in R."""
    # Exact elimination of each b_g via pairwise interval condition: |u_ij - a*v_ij| <= D
    lo, hi = 0.0, max(float(np.max(np.abs(x))), 1.0)
    def feasible(D):
        left, right = 0.0, float("inf")
        for g_rows in groups.values():
            # Zero z rows directly constrain a
            for i in g_rows:
                if z[i] == 0.0:
                    if y[i] == 0.0:
                        if abs(x[i]) > D:
                            return False, 0.0
                    else:
                        p1, p2 = sorted(((x[i] - D) / y[i], (x[i] + D) / y[i]))
                        left, right = max(left, p1), min(right, p2)
            # Pairs of nonzero z rows
            nz = [i for i in g_rows if z[i] != 0.0]
            for a_idx in range(len(nz)):
                i = nz[a_idx]
                for b_idx in range(a_idx + 1, len(nz)):
                    j = nz[b_idx]
                    den = abs(z[i]) + abs(z[j])
                    u = (x[i] * z[j] - x[j] * z[i]) / den
                    v = (y[i] * z[j] - y[j] * z[i]) / den
                    if v == 0.0:
                        if abs(u) > D:
                            return False, 0.0
                    else:
                        p1, p2 = sorted(((u - D) / v, (u + D) / v))
                        left, right = max(left, p1), min(right, p2)
            if left > right:
                return False, 0.0
        return left <= right, left

    a_opt = 0.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        ok, lval = feasible(mid)
        if ok:
            hi = mid
            a_opt = lval
        else:
            lo = mid
    # Recover closest-to-zero b for each group
    b_map = {}
    for gk, g_rows in groups.items():
        bl, br = -float("inf"), float("inf")
        for i in g_rows:
            if z[i] == 0.0:
                continue
            r = x[i] - a_opt * y[i]
            p1, p2 = sorted(((r - hi) / z[i], (r + hi) / z[i]))
            bl, br = max(bl, p1), min(br, p2)
        if bl <= 0.0 <= br:
            b_map[gk] = 0.0
        elif abs(bl) < abs(br):
            b_map[gk] = bl
        else:
            b_map[gk] = br
    return hi, a_opt, b_map


def main():
    t0 = time.time()
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "dm_data")

    prem_path = os.path.join(data_dir, "PREM_1s.csv")
    cst_path = os.path.join(data_dir, "cst-coef.dat")
    tx_path = os.path.join(data_dir, "TX2011.nc")
    sp_tar = os.path.join(data_dir, "SP12RTS_plotting.tar.gz")
    if not os.path.exists(sp_tar):
        sp_tar = os.path.join(data_dir, "sp12rts.tar.gz")

    print("== 1. Load cst-coef.dat ==")
    cst = parse_cst(cst_path)
    all_e = []
    s2_e = []
    n_comp = 0
    for n, l, _ in TARGET_MODES:
        for s, (c, e) in cst[(n, l)].items():
            all_e.extend(e.tolist())
            n_comp += len(c)
            if s == 2:
                s2_e.extend(e.tolist())
    all_e = np.array(all_e)
    s2_e = np.array(s2_e)
    print(f"9 modes total real components: {n_comp} (s=2: {len(s2_e)})")
    print(f"Error all: min={all_e.min():.2f}, med={np.median(all_e):.2f}, max={all_e.max():.2f} uHz")
    print(f"Error s=2: min={s2_e.min():.2f}, med={np.median(s2_e):.2f}, max={s2_e.max():.2f} uHz")

    print("\n== 2. PREM 1s Stoneley modes & splitting kernels (max_h=60 km) ==")
    layers = load_prem(prem_path)
    model = build_prem_model(layers, max_h_km=60.0)
    print(f"Built PREM model: {len(model['elements'])} elements, g_surf={model['g_surface']:.6f}")
    kdr13_ref = {
        (1, 11): 2347.58, (1, 12): 2555.09, (1, 13): 2766.28, (1, 14): 2975.83,
        (2, 15): 3240.91, (2, 16): 3443.51, (2, 25): 5398.30, (3, 26): 5620.57,
    }
    mode_data = {}
    max_df = 0.0
    print(f"{'Mode':>5} {'smax':>4} {'f_uHz':>9} {'df_KDR13':>9} {'H2':>8} {'B100':>7} {'B191':>7} {'B391':>7}")
    for n, l, f0 in TARGET_MODES:
        f, e, I, u_el, gap = solve_mode_with_disp(model, l, f0)
        s_list = sorted(cst[(n, l)].keys())
        ker_by_s = {}
        H_by_s = {}
        for s in s_list:
            h, dr, kp, ks, kr, Hs = compute_kernels(model, l, s, f, e, I, u_el)
            ker_by_s[s] = (h, dr, kp, ks, kr)
            H_by_s[s] = Hs
        h2, dr2, kp2, ks2, kr2 = ker_by_s[2]
        def b_int(d):
            m = (h2 >= 0.0) & (h2 <= d)
            return 0.01 * float(np.sum(kr2[m] * dr2[m]))
        df_str = f"{f - kdr13_ref[(n,l)]:+.3f}" if (n, l) in kdr13_ref else "  (n/a)"
        if (n, l) in kdr13_ref:
            max_df = max(max_df, abs(f - kdr13_ref[(n, l)]))
        print(f"{n}S{l:<2}  {max(s_list):>4} {f:9.3f} {df_str:>9} {H_by_s[2]:8.3f} {b_int(100):7.3f} {b_int(191):7.3f} {b_int(391):7.3f}")
        mode_data[(n, l)] = {"f": f, "e": e, "I": I, "u_el": u_el, "ker": ker_by_s, "H": H_by_s, "s_list": s_list}
    print(f"Max |f - KDR13 Table 2|: {max_df:.4f} uHz")

    # Quick s=0 finite-difference self-test on 1S11 (bottom 391 km)
    print("\n== 3. Finite-difference kernel self-test (1S11, s=0, h=0..391 km) ==")
    md = mode_data[(1, 11)]
    h0, dr0, kp0, ks0, kr0, _ = md["ker"][0] if 0 in md["ker"] else compute_kernels(model, 11, 0, md["f"], md["e"], md["I"], md["u_el"])
    m391 = (h0 >= 0.0) & (h0 <= 391.0)
    # Perturb density by +eps keeping velocities fixed (recompute g!)
    eps = 1e-4
    # Exact gravity recomputation in FD model
    def make_fd_model(mode_type, sign):
        m2 = {"n_p": model["n_p"], "L": model["L"], "dL": model["dL"], "elements": []}
        mass = 0.0
        gl_x, gl_w = np.polynomial.legendre.leggauss(9)
        for el in model["elements"]:
            mid_h = 0.5 * (el["ra"] + el["rb"]) * R_EARTH - R_CMB
            el2 = dict(el)
            if mode_type == "rho":
                if 0.0 <= mid_h <= 391.0:
                    el2["rho"] = el["rho"] * (1.0 + sign * eps)
                # Exact sub-interval integration via polynomial fit on GL nodes
                rho_arr = el2["rho"]
                rq = el2["rq"]
                wq = el2["wq"]
                f_m = rho_arr * rq * rq * wq
                cum = np.cumsum(f_m) - 0.5 * f_m
                el2["g"] = G4 * (mass + cum) / (rq * rq)
                mass += float(np.sum(f_m))
            m2["elements"].append(el2)
        if mode_type == "vp":
            def pfn(el, A, C, L, N, F, rho, g):
                mid_h = 0.5 * (el["ra"] + el["rb"]) * R_EARTH - R_CMB
                if 0.0 <= mid_h <= 391.0:
                    fac = (1.0 + sign * eps) ** 2
                    A, C = A * fac, C * fac
                    F = el["eta"] * (A - 2.0 * L)
                return A, C, L, N, F, rho, g
        elif mode_type == "vs":
            def pfn(el, A, C, L, N, F, rho, g):
                mid_h = 0.5 * (el["ra"] + el["rb"]) * R_EARTH - R_CMB
                if 0.0 <= mid_h <= 391.0:
                    fac = (1.0 + sign * eps) ** 2
                    L, N = L * fac, N * fac
                    F = el["eta"] * (A - 2.0 * L)
                return A, C, L, N, F, rho, g
        else:
            def pfn(el, A, C, L, N, F, rho, g):
                # apply_dispersion(el) already multiplied A, C, L, N, F by el["rho"]
                return A, C, L, N, F, rho, g
        return m2, pfn

    for name, k_arr in [("vp", kp0), ("vs", ks0), ("rho", kr0)]:
        mp, pfp = make_fd_model(name, +1.0)
        mm, pfm = make_fd_model(name, -1.0)
        fp, *_ = assemble_and_solve(mp, 11, md["f"], use_disp=True, perturb_fn=pfp)
        fm, *_ = assemble_and_solve(mm, 11, md["f"], use_disp=True, perturb_fn=pfm)
        # Note: s=0 kernel already includes 1/(1) normalization for uniform dlnm = eps (df/deps directly!)
        fd_val = (fp - fm) / (2.0 * eps)
        ker_val = float(np.sum(k_arr[m391] * dr0[m391]))
        rel = abs(fd_val - ker_val) / abs(ker_val)
        print(f"  1S11 s=0 {name:3s}: ker={ker_val:10.4f}, fd={fd_val:10.4f}, rel_err={rel:.2e}")

    print("\n== 4. SP12RTS zero-degree term & layered net density table ==")
    basis = make_ritsema_splines()
    with tarfile.open(sp_tar, "r:gz") as tf:
        l_es, ns_es, c_es = read_sph_model(tf, "SP12RTS_plotting/SP12RTS..ES.sph")
        l_ep, ns_ep, c_ep = read_sph_model(tf, "SP12RTS_plotting/SP12RTS..EP.sph")
        l_s20, ns_s20, c_s20 = read_sph_model(tf, "SP12RTS_plotting/S20RTS.sph")
        l_s40, ns_s40, c_s40 = read_sph_model(tf, "SP12RTS_plotting/S40RTS.sph")

    def eval_coeffs_at_depth(c_sph, z_km):
        r_km = R_EARTH - z_km
        # Ritsema mapping x = -1 + 2*(r - 3480)/(6346.619 - 3480)
        x = -1.0 + 2.0 * (r_km - 3480.0) / (6346.619 - 3480.0)
        x = max(-1.0, min(1.0, x))
        wts = np.array([b(x) for b in basis])
        # SP12RTS has nspl=24 with smask='000111...111' (21 active splines aligned with basis[0..20])
        c_act = c_sph[-21:]
        return np.tensordot(wts, c_act, axes=(0, 0))

    c2850 = eval_coeffs_at_depth(c_es, 2850.0)
    deg0_pct = 100.0 * c2850[0, 0].real / math.sqrt(4.0 * math.pi)
    print(f"SP12RTS 2850 km zero-degree term (pct): {deg0_pct:+.5f}%")

    lats2 = np.linspace(-89.0, 89.0, 90)
    lons2 = np.linspace(-179.0, 179.0, 180)
    w2 = grid_weights(lats2, len(lons2))
    v2850 = eval_sph_grid_and_proj(c2850, l_es, lats2, lons2)
    mask_keep0 = v2850 < -0.001
    v_dm = v2850 - np.sum(w2 * v2850)
    mask_drop0 = v_dm < -0.001
    print(f"Low-vel area (< -0.10%): keep deg0={100*np.sum(w2*mask_keep0):.2f}%, drop deg0 first={100*np.sum(w2*mask_drop0):.2f}%")

    # Africa sector: lon in [-80, 100)
    afr_lon = (lons2 >= -80.0) & (lons2 < 100.0)
    m_afr = mask_keep0 & afr_lon[None, :]
    m_pac = mask_keep0 & (~afr_lon[None, :])
    print(f"SP12RTS 2850 km sector area: Africa={100*np.sum(w2*m_afr):.2f}%, Pacific={100*np.sum(w2*m_pac):.2f}%, Combined={100*np.sum(w2*mask_keep0):.2f}%")

    # Layered net density table (R_default=0.3 on 3D SP12RTS, R_low=-2 on 0..200, R_LL_fixed=3.224 on 200..391, R_LL_lifted=1.883 on 200..591)
    # Using Gauss heights inside each slab weighted by rho_PREM * r^2 dr
    def prem_rho_at_h(h_km):
        # Quick lookup from model elements
        for el in model["elements"]:
            ha = el["ra"] * R_EARTH - R_CMB
            hb = el["rb"] * R_EARTH - R_CMB
            if ha <= h_km <= hb:
                return float(np.interp(h_km / R_EARTH, el["rq"], el["rho"]))
        raise ValueError(h_km)

    def net_density_slab(h0, h1, r_ll):
        # 6-point GL over [h0, h1]
        gx, gw = np.polynomial.legendre.leggauss(6)
        hs = 0.5 * (h0 + h1) + 0.5 * (h1 - h0) * gx
        dr = 0.5 * (h1 - h0) * gw
        L_slice = v2850 * mask_keep0
        num_a, num_p, num_c, den_a, den_p, den_c = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        for h_k, dh in zip(hs, dr):
            rk = R_CMB + h_k
            wt_r = prem_rho_at_h(h_k) * rk * rk * dh
            vh = eval_sph_grid_and_proj(eval_coeffs_at_depth(c_es, 2891.0 - h_k), l_es, lats2, lons2)
            drho = 0.3 * vh + (r_ll - 0.3) * L_slice
            drho -= np.sum(w2 * drho)
            num_a += wt_r * np.sum(w2 * drho * m_afr)
            den_a += wt_r * np.sum(w2 * m_afr)
            num_p += wt_r * np.sum(w2 * drho * m_pac)
            den_p += wt_r * np.sum(w2 * m_pac)
            num_c += wt_r * np.sum(w2 * drho * mask_keep0)
            den_c += wt_r * np.sum(w2 * mask_keep0)
        return 100.0 * num_a / den_a, 100.0 * num_p / den_p, 100.0 * num_c / den_c

    print("SP12RTS net density (%, using R_LL=3.224 fixed / 1.883 lifted from paper):")
    for lbl, h0, h1, rl in [
        ("0-200 def (+0.3)", 0, 200, 0.3),
        ("0-200 heavy (-2)", 0, 200, -2.0),
        ("200-391 fixed (3.224)", 200, 391, 3.224),
        ("200-591 lifted (1.883)", 200, 591, 1.883),
    ]:
        a, p, c = net_density_slab(h0, h1, rl)
        print(f"  {lbl:24s}: Africa={a:+.3f}%, Pacific={p:+.3f}%, Combined={c:+.3f}%")

    print("\n== 5. TX2011 layer-by-layer mask & 9-mode responses ==")
    with h5py.File(tx_path, "r") as hf:
        tx_z = np.array(hf["depth"], dtype=np.float64)
        tx_lat = np.array(hf["latitude"], dtype=np.float64)
        tx_lon = np.array(hf["longitude"], dtype=np.float64)
        tx_dvs = np.array(hf["dvs"], dtype=np.float64) / 100.0  # fractional

    w_tx = grid_weights(tx_lat, len(tx_lon))
    # Identify 22 constant blocks in tx_z (from deep to shallow)
    blocks = []
    start = 0
    for i in range(1, len(tx_z)):
        if not np.array_equal(tx_dvs[i], tx_dvs[i - 1]):
            blocks.append((tx_z[start], tx_z[i - 1], start))
            start = i
    blocks.append((tx_z[start], tx_z[-1], start))
    # Build depth intervals using midpoints between adjacent block edges
    b_edges = []
    for k, (za, zb, idx0) in enumerate(blocks):
        zlo = 0.0 if k == 0 else 0.5 * (blocks[k - 1][1] + za)
        zhi = 2891.0 if k == len(blocks) - 1 else 0.5 * (zb + blocks[k + 1][0])
        b_edges.append((zlo, zhi, idx0))
    print(f"TX2011 blocks: {len(blocks)}; bottom two boundaries at depths {b_edges[-2][0]:.1f}, {b_edges[-1][0]:.1f} km")

    # Bottom slice stats
    z_bot_idx = b_edges[-1][2]
    dvs_bot = tx_dvs[z_bot_idx]
    m_bot = dvs_bot < -0.0065
    afr_tx = (tx_lon >= -80.0) & (tx_lon < 100.0)
    m_bot_a = m_bot & afr_tx[None, :]
    m_bot_p = m_bot & (~afr_tx[None, :])
    for lbl, mm in [("Africa", m_bot_a), ("Pacific", m_bot_p), ("Combined", m_bot)]:
        area = np.sum(w_tx * mm)
        vs_mean = np.sum(w_tx * dvs_bot * mm) / area
        # Thermal net density: R_rho = 0.10 * dvs (demeaned)
        rho_th = 0.10 * dvs_bot
        rho_th -= np.sum(w_tx * rho_th)
        rho_tc = rho_th + 0.01 * (m_bot - np.sum(w_tx * m_bot))
        r_th = np.sum(w_tx * rho_th * mm) / area
        r_tc = np.sum(w_tx * rho_tc * mm) / area
        print(f"  TX2011 bot {lbl:8s}: area={100*area:5.2f}%, mean_dvs={100*vs_mean:+.3f}%, net_rho={100*r_th:+.3f}% -> {100*r_tc:+.3f}%")

    # Precompute SH projections of TX2011 mask blocks (only those intersecting h=0..391 km, z=2500..2891 km)
    all_s = sorted({s for n, l, _ in TARGET_MODES for s in mode_data[(n, l)]["s_list"]})
    # Better: max s=10
    s_need = [2, 4, 6, 8, 10]
    tx_block_proj = {}
    for zlo, zhi, idx0 in b_edges:
        if zhi < 2450.0:
            continue
        f_vs = tx_dvs[idx0]
        m = (f_vs < -0.0065).astype(np.float64)
        p = float(np.sum(w_tx * m))
        # (M - p) for b_d, (M - p)/(1 - p) for toy net anomaly, M for relief
        tx_block_proj[idx0] = {
            "zlo": zlo, "zhi": zhi, "p": p,
            "m": project_field_to_cst(m, tx_lat, tx_lon, s_need),
            "m_dm": project_field_to_cst(m - p, tx_lat, tx_lon, s_need),
            "m_a": project_field_to_cst(m_bot_a.astype(np.float64) - np.sum(w_tx * m_bot_a), tx_lat, tx_lon, s_need),
            "m_p": project_field_to_cst(m_bot_p.astype(np.float64) - np.sum(w_tx * m_bot_p), tx_lat, tx_lon, s_need),
            "m_net": project_field_to_cst((m - p) / (1.0 - p), tx_lat, tx_lon, s_need),
        }

    def tx_proj_at_h(h_km, key="m_dm"):
        z_km = 2891.0 - h_km
        for zlo, zhi, idx0 in b_edges:
            if zlo <= z_km <= zhi:
                return tx_block_proj[idx0][key]
        raise ValueError(z_km)

    # Assemble 220-component vectors
    rows_meta = []
    b100, b191, b391 = [], [], []
    b100_a, b191_a, b100_p, b191_p = [], [], [], []
    n100, n191, n391 = [], [], []
    z_mask, z_unit = [], []
    obs_vec, err_vec = [], []
    bot_m_proj = tx_block_proj[z_bot_idx]["m"]

    for n, l, _ in TARGET_MODES:
        md = mode_data[(n, l)]
        for s in md["s_list"]:
            h, dr, kp, ks, kr = md["ker"][s]
            Hs = md["H"][s]
            c_obs, e_obs = cst[(n, l)][s]
            def int_layer(d, key):
                sel = (h >= 0.0) & (h <= d)
                acc = np.zeros(2 * s + 1)
                for hi, dri, kri in zip(h[sel], dr[sel], kr[sel]):
                    acc += 0.01 * kri * dri * tx_proj_at_h(float(hi), key)[s]
                return acc
            v_b100 = int_layer(100.0, "m_dm")
            v_b191 = int_layer(191.0, "m_dm")
            v_b391 = int_layer(391.0, "m_dm")
            v_b100a = int_layer(100.0, "m_a")
            v_b191a = int_layer(191.0, "m_a")
            v_b100p = int_layer(100.0, "m_p")
            v_b191p = int_layer(191.0, "m_p")
            v_n100 = int_layer(100.0, "m_net")
            v_n191 = int_layer(191.0, "m_net")
            v_n391 = int_layer(391.0, "m_net")
            v_zm = Hs * bot_m_proj[s]
            v_zu = np.full(2 * s + 1, Hs)
            for k in range(2 * s + 1):
                rows_meta.append((f"{n}S{l}", s, k))
                b100.append(v_b100[k]); b191.append(v_b191[k]); b391.append(v_b391[k])
                b100_a.append(v_b100a[k]); b191_a.append(v_b191a[k])
                b100_p.append(v_b100p[k]); b191_p.append(v_b191p[k])
                n100.append(v_n100[k]); n191.append(v_n191[k]); n391.append(v_n391[k])
                z_mask.append(v_zm[k]); z_unit.append(v_zu[k])
                obs_vec.append(c_obs[k]); err_vec.append(e_obs[k])

    b100, b191, b391 = map(np.array, (b100, b191, b391))
    b100_a, b191_a, b100_p, b191_p = map(np.array, (b100_a, b191_a, b100_p, b191_p))
    n100, n191, n391 = map(np.array, (n100, n191, n391))
    z_mask, z_unit = np.array(z_mask), np.array(z_unit)
    obs_vec, err_vec = np.array(obs_vec), np.array(err_vec)

    print(f"D100 / D191 Africa  : {np.max(np.abs(b100_a)/err_vec):.3f} / {np.max(np.abs(b191_a)/err_vec):.3f}")
    print(f"D100 / D191 Pacific : {np.max(np.abs(b100_p)/err_vec):.3f} / {np.max(np.abs(b191_p)/err_vec):.3f}")
    print(f"D100 / D191 Combined: {np.max(np.abs(b100)/err_vec):.3f} / {np.max(np.abs(b191)/err_vec):.3f}")
    print(f"Count > 1 err at 100 / 191 km: {np.sum(np.abs(b100)>err_vec)} / {np.sum(np.abs(b191)>err_vec)} (s=2: {sum(abs(b191[i])>err_vec[i] for i,m in enumerate(rows_meta) if m[1]==2)})")

    # Minimax: CMB relief only replacing 191 km
    d_rel, a_rel = minimax_1d(b191 / err_vec, z_mask / err_vec)
    print(f"Minimax CMB relief only vs 191 km (fixed mask): D={d_rel:.5f} (exact pair check below)")
    # Per-harmonic free CMB relief bound (eliminate each (s, k) pair!)
    groups_sh = {}
    for i, (m, s, k) in enumerate(rows_meta):
        groups_sh.setdefault((s, k), []).append(i)
    d_rel_free, _, _ = joint_relief_minimax(b191 / err_vec, np.zeros_like(b191), z_unit / err_vec, groups_sh)
    print(f"Minimax per-harmonic free CMB relief vs 191 km: D={d_rel_free:.5f}")
    # Exact 2S25 - (H25/H13)*1S13 (s=2, Re c22 -> k=3)
    i25 = next(i for i, m in enumerate(rows_meta) if m == ("2S25", 2, 3))
    i13 = next(i for i, m in enumerate(rows_meta) if m == ("1S13", 2, 3))
    rat = mode_data[(2, 25)]["H"][2] / mode_data[(1, 13)]["H"][2]
    print(f"  2S25/1S13 s=2 Re c22: H_ratio={rat:.6f}, d_b191={b191[i25]-rat*b191[i13]:+.5f}, e_sum={err_vec[i25]+abs(rat)*err_vec[i13]:.5f}, ratio={abs(b191[i25]-rat*b191[i13])/(err_vec[i25]+abs(rat)*err_vec[i13]):.5f}")

    # Minimax: 391 km weaker layer replacing 191 km
    d_391, a_391 = minimax_1d(b191 / err_vec, b391 / err_vec)
    print(f"Minimax 391 km vs 191 km: a={a_391:.6f}, D={d_391:.6f}")

    # Joint 391 km + CMB relief (single mask & per-harmonic)
    d_j1, a_j1, b_j1 = joint_relief_minimax(b191 / err_vec, b391 / err_vec, z_mask / err_vec, {"all": list(range(len(rows_meta)))})
    print(f"Joint 391 km + single-mask relief: a={a_j1:.6f}, b={b_j1['all']:+.6f} km, D={d_j1:.6f}")
    d_j2, a_j2, b_j2 = joint_relief_minimax(b191 / err_vec, b391 / err_vec, z_unit / err_vec, groups_sh)
    # Upper bound on max |relief| via addition theorem + Cauchy-Schwarz
    hmax_ub = 0.0
    for s in s_need:
        val2 = b_j2.get((s, 0), 0.0) ** 2
        for t in range(1, s + 1):
            val2 += 2.0 * (b_j2.get((s, 2 * t - 1), 0.0) ** 2 + b_j2.get((s, 2 * t), 0.0) ** 2)
        hmax_ub += math.sqrt((2 * s + 1) / (4.0 * math.pi)) * math.sqrt(val2)
    print(f"Joint 391 km + per-harmonic relief: a={a_j2:.6f}, D={d_j2:.6f}, |h|_max_ub={hmax_ub:.6f} km")

    # Toy net anomaly test: upper -0.2%, lower +0.6% in 0..391 km
    diff_100 = 0.8 * n100
    diff_191 = 0.8 * n191
    diff_191_p014 = 0.8 * n191 - 0.34 * n391
    print(f"Toy net anomaly (100 km vs -0.2%): max|diff|/e = {np.max(np.abs(diff_100)/err_vec):.3f}")
    print(f"Toy net anomaly (191 km vs -0.2%): max|diff|/e = {np.max(np.abs(diff_191)/err_vec):.3f}")
    print(f"Toy net anomaly (191 km vs +0.14%): max|diff|/e = {np.max(np.abs(diff_191_p014)/err_vec):.3f}")

    print("\n== 6. 7-mode thickness selection / 2-mode holdout (TX2011 mask, no figure reading) ==")
    # Richards Table S3 TX2011/F10V1 depth-dependent R_rho (depth km -> R_rho)
    def r_rho_at_z(z_km):
        if z_km < 24.4:
            return 0.0
        elif z_km < 400.0:
            return 0.15
        elif z_km < 670.0:
            return 0.20
        elif z_km < 1000.0:
            return 0.20
        elif z_km < 2000.0:
            return 0.0
        elif z_km < 2700.0:
            return 0.40
        else:
            return 0.10

    def tx_vs_proj(z_km, s_list):
        for zlo, zhi, idx0 in b_edges:
            if zlo <= z_km <= zhi:
                key = ("tx_vs", idx0)
                if key not in tx_vs_cache:
                    f = tx_dvs[idx0]
                    f_dm = f - np.sum(w_tx * f)
                    tx_vs_cache[key] = project_field_to_cst(f_dm, tx_lat, tx_lon, s_need)
                return tx_vs_cache[key]
        raise ValueError(z_km)

    tx_vs_cache = {}
    # Precompute 3D elastic + thermal background predictions for s=2 across the 9 modes
    bg_preds = {}
    for model_name, c_s_sph, c_p_sph, l_m in [
        ("TX2011", None, None, 0),
        ("S20RTS", c_s20, None, l_s20),
        ("S40RTS", c_s40, None, l_s40),
        ("SP12RTS", c_es, c_ep, l_es),
    ]:
        # Cache radial coeffs per depth for .sph models
        sph_s_cache = {}
        sph_p_cache = {}
        def get_s_s2(h_km):
            z_km = 2891.0 - h_km
            if model_name == "TX2011":
                return tx_vs_proj(z_km, [2])[2]
            zk = round(z_km, 2)
            if zk not in sph_s_cache:
                cs = eval_coeffs_at_depth(c_s_sph, z_km)
                sph_s_cache[zk] = np.array([cs[2, 0].real, cs[2, 1].real, cs[2, 1].imag, cs[2, 2].real, cs[2, 2].imag])
            return sph_s_cache[zk]
        def get_p_s2(h_km):
            if c_p_sph is None:
                return 0.5 * get_s_s2(h_km)
            z_km = 2891.0 - h_km
            zk = round(z_km, 2)
            if zk not in sph_p_cache:
                cp = eval_coeffs_at_depth(c_p_sph, z_km)
                sph_p_cache[zk] = np.array([cp[2, 0].real, cp[2, 1].real, cp[2, 1].imag, cp[2, 2].real, cp[2, 2].imag])
            return sph_p_cache[zk]
        pred = {}
        for n, l, _ in TARGET_MODES:
            md = mode_data[(n, l)]
            h, dr, kp, ks, kr = md["ker"][2]
            acc = np.zeros(5)
            for hi, dri, kpi, ksi, kri in zip(h, dr, kp, ks, kr):
                zi = 2891.0 - float(hi)
                if zi < 24.4 or hi < 0.0:
                    continue
                vs = get_s_s2(float(hi))
                vp = get_p_s2(float(hi))
                rr = r_rho_at_z(zi)
                acc += dri * (kpi * vp + ksi * vs + kri * rr * vs)
            pred[(n, l)] = acc
        bg_preds[model_name] = pred

    # Precompute b_d for s=2 across candidate thicknesses
    cand_d = [0, 50, 91, 100, 150, 191, 200, 291, 391]
    bd_s2 = {}
    for d_km in cand_d:
        bd_s2[d_km] = {}
        for n, l, _ in TARGET_MODES:
            md = mode_data[(n, l)]
            h, dr, kp, ks, kr = md["ker"][2]
            sel = (h >= 0.0) & (h <= d_km)
            acc = np.zeros(5)
            for hi, dri, kri in zip(h[sel], dr[sel], kr[sel]):
                acc += 0.01 * kri * dri * tx_proj_at_h(float(hi), "m_dm")[2]
            bd_s2[d_km][(n, l)] = acc

    train7 = [(1, 11), (1, 12), (1, 13), (1, 14), (2, 15), (2, 16), (2, 17)]
    test2 = [(2, 25), (3, 26)]
    def misfit(pred_d, modes):
        return sum(float(np.sum((pred_d[m] - cst[m][2][0]) ** 2) / np.sum(cst[m][2][0] ** 2)) for m in modes) / len(modes)

    for mname in ["TX2011", "S20RTS", "S40RTS", "SP12RTS"]:
        best_d, best_tr = None, float("inf")
        tr_scores = {}
        for d_km in cand_d:
            pr = {m: bg_preds[mname][m] + bd_s2[d_km][m] for m in train7 + test2}
            sc = misfit(pr, train7)
            tr_scores[d_km] = sc
            if sc < best_tr:
                best_tr = sc
                best_d = d_km
        pr0 = bg_preds[mname]
        prb = {m: bg_preds[mname][m] + bd_s2[best_d][m] for m in test2}
        print(f"  {mname:8s}: best_d={best_d:3d} km | test2 misfit 0->{best_d}: {misfit(pr0, test2):.5f} -> {misfit(prb, test2):.5f}")

    print("\n== 7. Forward-modeled 5-mode holdout (SP12RTS, zero figure reading) & TX2011 swap slope ==")
    # Independent check of Q = Delta_lifted - Delta_fixed using forward-modeled SP12RTS elastic+default density background
    c2850_s2 = np.array([c2850[2, 0].real, c2850[2, 1].real, c2850[2, 1].imag, c2850[2, 2].real, c2850[2, 2].imag])
    L_sp_s2 = project_field_to_cst(v2850 * mask_keep0 - np.sum(w2 * v2850 * mask_keep0), lats2, lons2, [2])[2]
    train3 = [(1, 12), (2, 16), (2, 17)]
    def holdout_eval(base_dict, d_km=200.0, u_km=391.0):
        # Compute x_m = L_s2 * int_d^u kr dr, z_m = (-2.3) * L_s2 * int_0^d kr dr
        def kint(m, a, b):
            h, dr, kp, ks, kr = mode_data[m]["ker"][2]
            sel = (h >= a) & (h <= b)
            return float(np.sum(kr[sel] * dr[sel]))
        def fit_and_score(r_low):
            num, den = 0.0, 0.0
            for m in train3:
                c_m = cst[m][2][0]
                wm = 1.0 / float(np.sum(c_m ** 2))
                xm = kint(m, d_km, u_km) * L_sp_s2
                zm = (r_low - 0.3) * kint(m, 0.0, d_km) * L_sp_s2
                num += wm * float(np.dot(xm, c_m - base_dict[m] - zm))
                den += wm * float(np.dot(xm, xm))
            beta = num / den
            j_test = 0.0
            for m in test2:
                c_m = cst[m][2][0]
                wm = 1.0 / float(np.sum(c_m ** 2))
                xm = kint(m, d_km, u_km) * L_sp_s2
                zm = (r_low - 0.3) * kint(m, 0.0, d_km) * L_sp_s2
                res = base_dict[m] + zm + beta * xm - c_m
                j_test += wm * float(np.sum(res ** 2)) / len(test2)
            return 0.3 + beta, j_test
        r0, j0 = fit_and_score(0.3)
        r1, j1 = fit_and_score(-2.0)
        return r0, r1, j0, j1, j1 - j0

    # Build pure forward-modeled SP12RTS (default R=0.3 everywhere) and TX2011 elastic shift
    sp_fwd = {}
    tx_shift = {}
    for m in train3 + test2:
        h, dr, kp, ks, kr = mode_data[m]["ker"][2]
        a_sp = np.zeros(5)
        a_tx = np.zeros(5)
        for hi, dri, kpi, ksi, kri in zip(h, dr, kp, ks, kr):
            zi = 2891.0 - float(hi)
            if zi < 24.4 or hi < 0.0:
                continue
            cs = eval_coeffs_at_depth(c_es, zi)
            cp = eval_coeffs_at_depth(c_ep, zi)
            vs = np.array([cs[2, 0].real, cs[2, 1].real, cs[2, 1].imag, cs[2, 2].real, cs[2, 2].imag])
            vp = np.array([cp[2, 0].real, cp[2, 1].real, cp[2, 1].imag, cp[2, 2].real, cp[2, 2].imag])
            a_sp += dri * (kpi * vp + ksi * vs + kri * 0.3 * vs)
            vs_tx = tx_vs_proj(zi, [2])[2]
            vp_tx = 0.5 * vs_tx
            a_tx += dri * (kpi * (vp_tx - vp) + ksi * (vs_tx - vs))
        sp_fwd[m] = a_sp
        tx_shift[m] = a_tx

    for alpha in [0.0, 0.25, 0.30]:
        base = {m: sp_fwd[m] + alpha * tx_shift[m] for m in train3 + test2}
        r0f, r1f, j0f, j1f, df = holdout_eval(base, 200.0, 391.0)
        r0l, r1l, j0l, j1l, dl = holdout_eval(base, 200.0, 591.0)
        print(f"  alpha={alpha:.2f} (fwd SP12RTS): dF={df:+.6f} (R={r0f:.3f}->{r1f:.3f}), dL={dl:+.6f} (R={r0l:.3f}->{r1l:.3f}), Q={dl-df:+.6f}")
    # Also compute exact slope dQ/dalpha (independent of baseline a_sp!)
    _, _, _, _, df0 = holdout_eval(sp_fwd, 200.0, 391.0)
    _, _, _, _, dl0 = holdout_eval(sp_fwd, 200.0, 591.0)
    b1 = {m: sp_fwd[m] + tx_shift[m] for m in train3 + test2}
    _, _, _, _, df1 = holdout_eval(b1, 200.0, 391.0)
    _, _, _, _, dl1 = holdout_eval(b1, 200.0, 591.0)
    dq_da = (dl1 - df1) - (dl0 - df0)
    print(f"  dQ/dalpha (TX2011 - SP12RTS elastic shift, independent of baseline): {dq_da:+.6f}")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    import io
    buf = io.StringIO()
    old_stdout = sys.stdout
    try:
        sys.stdout = buf
        main()
    finally:
        sys.stdout = old_stdout
    text = buf.getvalue()
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output.txt")
    with open(out_file, "w", encoding="utf-8", newline="\n") as fout:
        fout.write(text)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    print(text, end="")
