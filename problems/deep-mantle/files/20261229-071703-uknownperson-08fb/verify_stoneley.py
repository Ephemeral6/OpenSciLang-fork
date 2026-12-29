"""Independent full self-gravitating radial spheroidal normal-mode solver
and degree-0/degree-2 kernel verification for deep-mantle-stoneley-kernel-weights.

Does NOT read, import, or execute the author's stoneley_kernels.py or analyze.py.
Uses order-4 GLL spectral elements (different order & mesh from the author's p=6)
and isotropic PREM (Dziewonski & Anderson 1981 Table I, 3 km ocean, G=6.6723e-11).
"""
from __future__ import annotations

import json
import math
import time
import numpy as np
from scipy import sparse
from scipy.sparse import linalg as spla
from scipy.special import eval_legendre, lpmv

A_EARTH = 6371.0e3  # m
R_CMB = 3480.0e3    # m
G_CONST = 6.6723e-11
Q_REF_OMEGA = 2.0 * math.pi  # 1 s reference period

# Isotropic PREM (Dziewonski & Anderson 1981, Table I, 3 km ocean).
# Each entry: (r_lo_km, r_hi_km, is_fluid, rho_poly, vp_poly, vs_poly, Q_kappa, Q_mu)
# Polynomials in x = r / 6371 km, ascending powers [c0, c1, c2, c3].
PREM_LAYERS = [
    (0.0,    1221.5, False, (13.0885,  0.0,     -8.8381,  0.0),    (11.2622,   0.0,      -6.3640,   0.0),     (3.6678,   0.0,      -4.4475,   0.0),     1327.7,   84.6),
    (1221.5, 3480.0, True,  (12.5815, -1.2638,  -3.6426, -5.5281), (11.0487,  -4.0362,    4.8023, -13.5732),  (0.0,),                                    57827.0,  math.inf),
    (3480.0, 3630.0, False, (7.9565,  -6.4761,   5.5283, -3.0807), (15.3891,  -5.3181,    5.5242,  -2.5514),  (6.9254,   1.4672,   -2.0834,   0.9783),  57827.0,  312.0),
    (3630.0, 5600.0, False, (7.9565,  -6.4761,   5.5283, -3.0807), (24.9520, -40.4673,   51.4832, -26.6419),  (11.1671, -13.7818,   17.4575,  -9.2777),  57827.0,  312.0),
    (5600.0, 5701.0, False, (7.9565,  -6.4761,   5.5283, -3.0807), (29.2766, -23.6027,    5.5242,  -2.5514),  (22.3459, -17.2473,   -2.0834,   0.9783),  57827.0,  312.0),
    (5701.0, 5771.0, False, (5.3197,  -1.4836),                    (19.0957,  -9.8672),                       (9.9839,  -4.9324),                       57827.0,  143.0),
    (5771.0, 5971.0, False, (11.2494, -8.0298),                    (39.7027, -32.6166),                       (22.3512, -18.5856),                      57827.0,  143.0),
    (5971.0, 6151.0, False, (7.1089,  -3.8045),                    (20.3926, -12.2569),                       (8.9496,  -4.4597),                       57827.0,  143.0),
    (6151.0, 6291.0, False, (2.6910,   0.6924),                    (4.1875,    3.9382),                       (2.1519,   2.3481),                       57827.0,  80.0),
    (6291.0, 6346.6, False, (2.6910,   0.6924),                    (4.1875,    3.9382),                       (2.1519,   2.3481),                       57827.0,  600.0),
    (6346.6, 6356.0, False, (2.900,),                              (6.800,),                                  (3.900,),                                 57827.0,  600.0),
    (6356.0, 6368.0, False, (2.600,),                              (5.800,),                                  (3.200,),                                 57827.0,  600.0),
    (6368.0, 6371.0, True,  (1.020,),                              (1.450,),                                  (0.0,),                                   57827.0,  math.inf),
]


def poly_eval(coeffs, x):
    val = np.zeros_like(x, dtype=np.float64)
    for p, c in enumerate(coeffs):
        val += c * (x ** p)
    return val


def poly_deriv(coeffs, x):
    val = np.zeros_like(x, dtype=np.float64)
    for p, c in enumerate(coeffs):
        if p >= 1:
            val += p * c * (x ** (p - 1))
    return val


def gll_nodes_weights_diff(n: int):
    """Gauss-Lobatto-Legendre nodes, weights, and differentiation matrix of order n."""
    if n == 1:
        return np.array([-1.0, 1.0]), np.array([1.0, 1.0]), np.array([[-0.5, 0.5], [-0.5, 0.5]])
    # Interior nodes are roots of P_n'(x), found via Golub-Welsch / Newton on P_n'(x)
    # Initial Chebyshev guesses
    xi = -np.cos(np.pi * np.arange(n + 1) / n)
    for _ in range(30):
        P = np.zeros((n + 1, n + 1))
        P[0] = 1.0
        P[1] = xi
        for k in range(2, n + 1):
            P[k] = ((2 * k - 1) * xi * P[k - 1] - (k - 1) * P[k - 2]) / k
        dx = (xi * P[n] - P[n - 1]) / ((n + 1) * P[n])
        # Don't move endpoints
        dx[0] = 0.0
        dx[-1] = 0.0
        xi -= dx
        if np.max(np.abs(dx)) < 1e-15:
            break
    Pn = eval_legendre(n, xi)
    w = 2.0 / (n * (n + 1) * Pn * Pn)
    D = np.zeros((n + 1, n + 1))
    for i in range(n + 1):
        for j in range(n + 1):
            if i != j:
                D[i, j] = (Pn[i] / Pn[j]) / (xi[i] - xi[j])
    D[0, 0] = -n * (n + 1) / 4.0
    D[-1, -1] = n * (n + 1) / 4.0
    return xi, w, D


def build_mesh(order: int = 4, fine_cmb_km: float = 10.0, coarse_km: float = 80.0, crust_km: float = 12.0):
    """Build spectral element mesh with exact PREM discontinuities."""
    xi, wq, D = gll_nodes_weights_diff(order)
    # Exact shell boundaries so every shell integral aligns with element edges
    shell_breaks = {3380.0, 3480.0, 3530.0, 3580.0, 3630.0, 3680.0, 3730.0, 3780.0, 3871.0}
    elems = []
    for li, layer in enumerate(PREM_LAYERS):
        r0, r1 = layer[0], layer[1]
        pts = sorted({r0, r1} | {b for b in shell_breaks if r0 < b < r1})
        for a_km, b_km in zip(pts[:-1], pts[1:]):
            mid = 0.5 * (a_km + b_km)
            if 3380.0 <= mid <= 3871.0:
                h = fine_cmb_km
            elif mid >= 6000.0:
                h = min(coarse_km, 40.0) if b_km - a_km > 20.0 else max(crust_km, b_km - a_km)
            else:
                h = coarse_km
            ne = max(1, int(math.ceil((b_km - a_km) / h)))
            edges = np.linspace(a_km, b_km, ne + 1) * 1.0e3
            for e in range(ne):
                elems.append((li, edges[e], edges[e + 1], layer[2]))

    # Assign DOFs: U and P continuous everywhere; V continuous within solid/fluid blocks,
    # discontinuous across fluid-solid interfaces (ICB, CMB, seafloor).
    n_el = len(elems)
    n_loc = order + 1
    u_id = np.zeros((n_el, n_loc), dtype=np.int32)
    v_id = np.zeros((n_el, n_loc), dtype=np.int32)
    p_id = np.zeros((n_el, n_loc), dtype=np.int32)

    cur_u = cur_v = cur_p = 0
    for e, (li, ra, rb, is_fl) in enumerate(elems):
        for k in range(n_loc):
            if k == 0 and e > 0:
                u_id[e, k] = u_id[e - 1, -1]
                p_id[e, k] = p_id[e - 1, -1]
                if is_fl == elems[e - 1][3]:
                    v_id[e, k] = v_id[e - 1, -1]
                else:
                    v_id[e, k] = cur_v
                    cur_v += 1
            else:
                u_id[e, k] = cur_u
                cur_u += 1
                v_id[e, k] = cur_v
                cur_v += 1
                p_id[e, k] = cur_p
                cur_p += 1

    # Shift indices into single vector [U..., V..., P...]
    v_id += cur_u
    p_id += cur_u + cur_v
    n_tot = cur_u + cur_v + cur_p

    # Precompute radial coordinates, weights, and un-dispersed PREM properties
    r = np.zeros((n_el, n_loc))
    jac = np.zeros(n_el)
    rho = np.zeros((n_el, n_loc))
    drho = np.zeros((n_el, n_loc))
    vp = np.zeros((n_el, n_loc))
    vs = np.zeros((n_el, n_loc))
    qk = np.zeros((n_el, n_loc))
    qm = np.zeros((n_el, n_loc))
    is_fluid = np.zeros(n_el, dtype=bool)

    for e, (li, ra, rb, is_fl) in enumerate(elems):
        layer = PREM_LAYERS[li]
        re = 0.5 * (rb + ra) + 0.5 * (rb - ra) * xi
        xe = re / A_EARTH
        r[e] = re
        jac[e] = 0.5 * (rb - ra)
        rho[e] = poly_eval(layer[3], xe) * 1.0e3
        drho[e] = poly_deriv(layer[3], xe) * 1.0e3 / A_EARTH
        vp[e] = poly_eval(layer[4], xe) * 1.0e3
        vs[e] = poly_eval(layer[5], xe) * 1.0e3
        qk[e] = layer[6]
        qm[e] = layer[7]
        is_fluid[e] = is_fl

    # Exact background gravity g(r) by integrating rho(r) r^2 analytically per element
    g = np.zeros((n_el, n_loc))
    mass = 0.0
    moi = 0.0
    for e in range(n_el):
        # Cumulative mass inside element using spectral integration of rho*r^2
        f = rho[e] * (r[e] ** 2)
        # Solve D * M_loc = jac * f with M_loc(0) = 0? Better integrate via exact GLL antiderivative
        # Use exact polynomial integration on each element via Gauss-Legendre?
        # Here f is degree <= 5, and order=4 GLL integrates degree <= 7 accurately.
        # Compute antiderivative at each GLL node via Lagrange basis matrix on element
        M_cum = np.zeros(n_loc)
        for k in range(1, n_loc):
            # Integrate from xi[0]=-1 to xi[k] by mapping 5-pt Gauss-Legendre on [-1, xi[k]]
            gx, gw = np.polynomial.legendre.leggauss(6)
            sub_xi = 0.5 * (xi[k] + 1.0) * gx + 0.5 * (xi[k] - 1.0)
            sub_r = 0.5 * (elems[e][2] + elems[e][1]) + 0.5 * (elems[e][2] - elems[e][1]) * sub_xi
            sub_rho = poly_eval(PREM_LAYERS[elems[e][0]][3], sub_r / A_EARTH) * 1.0e3
            M_cum[k] = 0.5 * (xi[k] + 1.0) * jac[e] * np.sum(gw * sub_rho * (sub_r ** 2))
        M_here = mass + M_cum
        rr = r[e]
        g[e] = np.where(rr > 0.0, 4.0 * math.pi * G_CONST * M_here / np.maximum(rr, 1.0) ** 2, 0.0)
        mass += float(jac[e] * np.sum(wq * f))
        moi += float(jac[e] * np.sum(wq * rho[e] * (r[e] ** 4)))
    total_mass = 4.0 * math.pi * mass
    moi_factor = (8.0 * math.pi / 3.0) * moi / (total_mass * A_EARTH ** 2)

    return dict(
        order=order, xi=xi, wq=wq, D=D, elems=elems,
        u_id=u_id, v_id=v_id, p_id=p_id, n_tot=n_tot,
        n_u=cur_u, n_v=cur_v, n_p=cur_p,
        r=r, jac=jac, rho=rho, drho=drho, vp=vp, vs=vs, qk=qk, qm=qm,
        g=g, is_fluid=is_fluid, total_mass=total_mass, moi_factor=moi_factor,
    )


def moduli_at_omega(mesh, omega: float, rho_scale=None, vs_scale=None, vp_scale=None):
    """Compute physically dispersed (kappa, mu, rho) from PREM 1s reference."""
    rho = mesh["rho"] if rho_scale is None else mesh["rho"] * rho_scale
    vs = mesh["vs"] if vs_scale is None else mesh["vs"] * vs_scale
    vp = mesh["vp"] if vp_scale is None else mesh["vp"] * vp_scale
    mu_0 = rho * vs * vs
    kap_0 = rho * (vp * vp - (4.0 / 3.0) * vs * vs)
    log_rat = (2.0 / math.pi) * math.log(max(omega, 1e-12) / Q_REF_OMEGA)
    # Physical dispersion: M(omega) = M(omega_ref) * (1 + (2/(pi*Q)) * log(omega/omega_ref))
    mu = np.where(np.isfinite(mesh["qm"]), mu_0 * (1.0 + log_rat / mesh["qm"]), 0.0)
    kap = kap_0 * (1.0 + log_rat / mesh["qk"])
    return kap, mu, rho


def assemble_system(mesh, l: int, omega: float, rho_scale=None, vs_scale=None, vp_scale=None):
    """Assemble sparse symmetric generalized eigenvalue problem (A, M) for spheroidal mode l.

    Uses standard radial basis functions U, V (unscaled by sqrt(l(l+1)) in angular factor L=l(l+1)).
    Note: Poisson equation is included directly as a saddle-point block in A with zero block in M.
    """
    L = float(l * (l + 1))
    n_el = len(mesh["elems"])
    n_loc = mesh["order"] + 1
    D = mesh["D"]
    wq = mesh["wq"]
    kap, mu, rho = moduli_at_omega(mesh, omega, rho_scale, vs_scale, vp_scale)
    g = mesh["g"]
    # If rho perturbed, recompute g consistently (required for exact FD check of K0_rho)
    if rho_scale is not None:
        g = np.zeros_like(g)
        mass = 0.0
        for e in range(n_el):
            rr = mesh["r"][e]
            f = rho[e] * rr * rr
            # Integrate cumulative mass using simple spectral matrix (fine since rho_scale is shell-constant)
            # For accuracy across shell endpoints, do 6-pt GL from -1 to xi[k]
            M_cum = np.zeros(n_loc)
            xi = mesh["xi"]
            jac = mesh["jac"][e]
            # Approximate rho linearly/polynomially on element
            for k in range(1, n_loc):
                sub_f = np.sum(wq * f) * 0.0  # placeholder
            # Exact spectral integration via Vandermonde antiderivative
            Vmat = np.vander(xi, N=n_loc, increasing=True)
            coeffs = np.linalg.solve(Vmat, f)
            p_int = np.array([coeffs[p] / (p + 1) for p in range(n_loc)])
            vals = np.array([sum(p_int[p] * (x ** (p + 1) - (-1.0) ** (p + 1)) for p in range(n_loc)) for x in xi])
            M_cum = jac * vals
            g[e] = np.where(rr > 0.0, 4.0 * math.pi * G_CONST * (mass + M_cum) / np.maximum(rr, 1.0) ** 2, 0.0)
            mass += float(M_cum[-1])

    rows_A, cols_A, vals_A = [], [], []
    rows_M, cols_M, vals_M = [], [], []

    for e in range(n_el):
        jac = mesh["jac"][e]
        r = mesh["r"][e]
        r2 = r * r
        wt = jac * wq * r2
        De = D / jac  # d/dr matrix
        rh = rho[e]
        kp = kap[e]
        m = mu[e]
        ge = g[e]
        is_fl = mesh["is_fluid"][e]

        # Regularize r=0 (node 0 of element 0): for l>=1, U(0)=V(0)=P(0)=0 enforced by BC below.
        inv_r = np.where(r > 0.0, 1.0 / np.maximum(r, 1.0), 0.0)

        # Mass matrix M: rho * (U^2 + L V^2) * r^2
        Muu = np.diag(wt * rh)
        Mvv = np.diag(wt * rh * L)

        # Elastic potential energy:
        #   kappa * (U' + (2U - L V)/r)^2
        # + (4/3) mu * (U' - U/r + L V/(2r))^2
        # + L mu * (V' - V/r + U/r)^2
        # + L (L - 2) mu * (V/r)^2
        Bu_X = De + np.diag(2.0 * inv_r)
        Bv_X = np.diag(-L * inv_r)
        A_uu = Bu_X.T @ np.diag(wt * kp) @ Bu_X
        A_uv = Bu_X.T @ np.diag(wt * kp) @ Bv_X
        A_vv = Bv_X.T @ np.diag(wt * kp) @ Bv_X

        if not is_fl:
            Bu_s = De + np.diag(-inv_r)
            Bv_s = np.diag(0.5 * L * inv_r)
            w_s = wt * (4.0 / 3.0) * m
            A_uu += Bu_s.T @ np.diag(w_s) @ Bu_s
            A_uv += Bu_s.T @ np.diag(w_s) @ Bv_s
            A_vv += Bv_s.T @ np.diag(w_s) @ Bv_s

            Bu_t = np.diag(inv_r)
            Bv_t = De + np.diag(-inv_r)
            w_t = wt * L * m
            A_uu += Bu_t.T @ np.diag(w_t) @ Bu_t
            A_uv += Bu_t.T @ np.diag(w_t) @ Bv_t
            A_vv += Bv_t.T @ np.diag(w_t) @ Bv_t

            A_vv += np.diag(wt * L * (L - 2.0) * m * inv_r * inv_r)

        # Static gravity: rho * (4 pi G rho U^2 - 2 g U (2U - L V) / r)
        A_uu += np.diag(wt * rh * (4.0 * math.pi * G_CONST * rh - 4.0 * ge * inv_r))
        A_uv += np.diag(wt * rh * (ge * L * inv_r))

        # Perturbed gravity coupling: 2 rho (U P' + L V P / r) -> symmetric off-diag rho (U P' + L V P / r)
        A_up = np.diag(wt * rh) @ De
        A_vp = np.diag(wt * rh * L * inv_r)

        # Poisson term: (1 / (4 pi G)) * (P'^2 + L (P/r)^2) with MINUS sign so saddle point matches -omega^2 M?
        # Wait: check variational sign!
        # L = E_el + E_g + 2 int rho (U P' + L V P/r) + (1/(4piG)) int (P'^2 + L P^2/r^2) + ((l+1)/(4piG)) a P(a)^2
        # Variation w.r.t. P gives: rho (U P' + ...) + (1/4piG) (P' delta P' + ...)=0 -> Poisson eq nabla^2 phi_1 = 4 pi G nabla.(rho s).
        # Wait: for the quadratic functional, P enters as -1/(4piG) int |grad P|^2!
        # Verify: vary w.r.t. P of [2 int rho s.grad P - (1/4piG) int |grad P|^2] = 0
        # => -2 div(rho s) + (2/4piG) nabla^2 P = 0 => nabla^2 P = 4 pi G div(rho s)!
        # Substituting back: 2 int rho s.grad P - (1/4piG) int |grad P|^2 = +(1/4piG) int |grad P|^2 > 0!
        # So in A = [[K_uu, K_uv, K_up], [K_vu, K_vv, K_vp], [K_pu, K_pv, K_pp]], K_pp is NEGATIVE definite!
        inv4pG = 1.0 / (4.0 * math.pi * G_CONST)
        # True Lagrangian: +2 int rho s . grad P + (1/4piG) int |grad P|^2 + ((l+1)/4piG) a P(a)^2
        # Variation w.r.t. P gives nabla^2 P = -4 pi G div(rho s) = 4 pi G delta_rho_Euler.
        # Eliminating P yields -(1/4piG) int |grad P|^2 < 0 (destabilizing self-gravitation).
        A_pp = inv4pG * (De.T @ np.diag(wt) @ De + np.diag(wt * L * inv_r * inv_r))

        ui, vi, pi = mesh["u_id"][e], mesh["v_id"][e], mesh["p_id"][e]

        def add_block(I_idx, J_idx, blk, rows, cols, vals):
            ii = np.repeat(I_idx, n_loc)
            jj = np.tile(J_idx, n_loc)
            rows.append(ii)
            cols.append(jj)
            vals.append(blk.ravel())

        add_block(ui, ui, A_uu, rows_A, cols_A, vals_A)
        add_block(ui, vi, A_uv, rows_A, cols_A, vals_A)
        add_block(vi, ui, A_uv.T, rows_A, cols_A, vals_A)
        add_block(vi, vi, A_vv, rows_A, cols_A, vals_A)
        add_block(ui, pi, A_up, rows_A, cols_A, vals_A)
        add_block(pi, ui, A_up.T, rows_A, cols_A, vals_A)
        add_block(vi, pi, A_vp, rows_A, cols_A, vals_A)
        add_block(pi, vi, A_vp.T, rows_A, cols_A, vals_A)
        add_block(pi, pi, A_pp, rows_A, cols_A, vals_A)

        add_block(ui, ui, Muu, rows_M, cols_M, vals_M)
        add_block(vi, vi, Mvv, rows_M, cols_M, vals_M)

    n_tot = mesh["n_tot"]
    A = sparse.coo_matrix((np.concatenate(vals_A), (np.concatenate(rows_A), np.concatenate(cols_A))), shape=(n_tot, n_tot)).tocsc()
    M = sparse.coo_matrix((np.concatenate(vals_M), (np.concatenate(rows_M), np.concatenate(cols_M))), shape=(n_tot, n_tot)).tocsc()

    # Exterior gravity boundary term at r = a: +((l+1)/(4piG)) * a * P(a)^2
    p_surf = mesh["p_id"][-1, -1]
    A = A.tolil()
    A[p_surf, p_surf] += (l + 1.0) * A_EARTH / (4.0 * math.pi * G_CONST)

    # Zero Dirichlet BC at r = 0 for l >= 1 on U, V, P
    if l >= 1:
        bc = [mesh["u_id"][0, 0], mesh["v_id"][0, 0], mesh["p_id"][0, 0]]
        for idx in bc:
            A[idx, :] = 0.0
            A[:, idx] = 0.0
            A[idx, idx] = 1.0e20
    # Regularize zero rows/cols in M? No, P block stays 0 in M; shift-invert A - sigma M handles it cleanly!
    return A.tocsc(), M.tocsc(), g, kap, mu, rho


def solve_mode_at_omega(mesh, l: int, f_target_uHz: float, n_eigs: int = 4, rho_scale=None, vs_scale=None, vp_scale=None):
    omega = 2.0 * math.pi * f_target_uHz * 1.0e-6
    A, M, g, kap, mu, rho = assemble_system(mesh, l, omega, rho_scale, vs_scale, vp_scale)
    sigma = omega * omega
    op = A - sigma * M
    lu = spla.splu(op)
    # Shift-invert on real symmetric indefinite A - sigma M
    class ShiftInv(spla.LinearOperator):
        def __init__(self):
            super().__init__(dtype=np.float64, shape=A.shape)
        def _matvec(self, x):
            return lu.solve(x)
    evals, evecs = spla.eigsh(A, k=n_eigs, M=M, sigma=sigma, OPinv=ShiftInv(), which="LM", tol=1e-11)
    # Pick eigenmode closest to f_target with highest CMB +/- 400 km kinetic energy fraction
    L = float(l * (l + 1))
    best = None
    for i in range(len(evals)):
        if evals[i] <= 0:
            continue
        f_uHz = math.sqrt(float(evals[i])) / (2.0 * math.pi) * 1.0e6
        if abs(f_uHz - f_target_uHz) / f_target_uHz > 0.025:
            continue
        vec = evecs[:, i]
        U = vec[mesh["u_id"]]
        V = vec[mesh["v_id"]]
        P = vec[mesh["p_id"]]
        # Kinetic energy density
        ke_el = np.sum(mesh["wq"] * (mesh["r"] ** 2) * rho * (U * U + L * V * V), axis=1) * mesh["jac"]
        tot_ke = float(np.sum(ke_el))
        mid_r = 0.5 * (mesh["r"][:, 0] + mesh["r"][:, -1])
        cmb_ke = float(np.sum(ke_el[np.abs(mid_r - R_CMB) <= 400.0e3]))
        frac = cmb_ke / tot_ke
        score = (frac, -abs(f_uHz - f_target_uHz))
        if best is None or score > best[0]:
            best = (score, f_uHz, U, V, P, frac, tot_ke, g, kap, mu, rho)
    if best is None:
        raise RuntimeError(f"No mode found near l={l}, f={f_target_uHz} uHz; got {[math.sqrt(max(e,0))/(2*math.pi)*1e6 for e in evals]}")
    return best[1:]


def solve_stoneley_dispersed(mesh, l: int, f_guess_uHz: float):
    f = f_guess_uHz
    for _ in range(3):
        out = solve_mode_at_omega(mesh, l, f, n_eigs=4)
        f = out[0]
    return out


def solve_poisson_s(mesh, l_s: int, delta_rho_el):
    """Solve radial s-order Poisson equation: d/dr(r^2 dPhi/dr) - s(s+1) Phi = 4 pi G r^2 delta_rho
    with regularity at r=0 and outer BC Phi'(a) + (s+1)/a Phi(a) = 0.
    Weak form: int (Phi' psi' + s(s+1) Phi psi/r^2) r^2 dr + (s+1) a Phi(a) psi(a) = -4 pi G int delta_rho psi r^2 dr.
    """
    S = float(l_s * (l_s + 1))
    n_el = len(mesh["elems"])
    n_loc = mesh["order"] + 1
    D = mesh["D"]
    wq = mesh["wq"]
    # Continuous scalar DOF IDs (same layout as U minus n_u offset)
    pid = mesh["u_id"]
    n_p = mesh["n_u"]
    rows, cols, vals = [], [], []
    rhs = np.zeros(n_p)
    for e in range(n_el):
        jac = mesh["jac"][e]
        r = mesh["r"][e]
        wt = jac * wq * r * r
        De = D / jac
        inv_r = np.where(r > 0.0, 1.0 / np.maximum(r, 1.0), 0.0)
        Ke = De.T @ np.diag(wt) @ De + np.diag(wt * S * inv_r * inv_r)
        fe = -4.0 * math.pi * G_CONST * wt * delta_rho_el[e]
        idx = pid[e]
        rows.append(np.repeat(idx, n_loc))
        cols.append(np.tile(idx, n_loc))
        vals.append(Ke.ravel())
        np.add.at(rhs, idx, fe)
    K = sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_p, n_p)).tocsc()
    K = K.tolil()
    K[pid[-1, -1], pid[-1, -1]] += (l_s + 1.0) * A_EARTH
    if l_s >= 1:
        K[pid[0, 0], :] = 0.0
        K[:, pid[0, 0]] = 0.0
        K[pid[0, 0], pid[0, 0]] = 1.0e20
        rhs[pid[0, 0]] = 0.0
    phi_vec = spla.spsolve(K.tocsc(), rhs)
    Phi = phi_vec[pid]
    dPhi = np.array([(D / mesh["jac"][e]) @ Phi[e] for e in range(n_el)])
    return Phi, dPhi


def compute_kernels_and_shells(mesh, l: int, mode_out, s_deg: int = 2, v_cmb_choice: str = "mean"):
    """Independently compute K0 and K2 density, Vs, Vp kernels & shell integrals [uHz / 100% dlnm]."""
    f_uHz, U, V, P, frac, tot_ke, g, kap, mu, rho = mode_out
    omega = 2.0 * math.pi * f_uHz * 1.0e-6
    L = float(l * (l + 1))
    S = float(s_deg * (s_deg + 1))
    n_el = len(mesh["elems"])
    D = mesh["D"]
    wq = mesh["wq"]
    # Factor converting delta(omega^2 * I) / (2 * omega^2 * I) * f_uHz -> uHz per unit dlnm
    norm = f_uHz / (2.0 * omega * omega * tot_ke)

    # Radial derivatives and strain components per element
    dU = np.array([(D / mesh["jac"][e]) @ U[e] for e in range(n_el)])
    dV = np.array([(D / mesh["jac"][e]) @ V[e] for e in range(n_el)])
    dP = np.array([(D / mesh["jac"][e]) @ P[e] for e in range(n_el)])
    r = mesh["r"]
    inv_r = np.where(r > 0.0, 1.0 / np.maximum(r, 1.0), 0.0)
    X = dU + (2.0 * U - L * V) * inv_r

    # Angular factors for degree s (with Gamma = int |Y|^2 Y_s0 divided out):
    # B1 = L - S/2, B2 = (L - 1 - S/2)(L - S/2), B_grad = S/2
    B1 = L - 0.5 * S
    B2 = (L - 1.0 - 0.5 * S) * B1
    B_grad = 0.5 * S

    # Kinetic energy density (negative contribution to delta omega^2): -omega^2 rho (U^2 + B1 V^2)
    k_ke = -omega * omega * rho * (U * U + B1 * V * V)

    # Bulk modulus kappa: kappa * X^2
    k_kap = kap * X * X

    # Shear modulus mu:
    # (4/3) mu (U' - U/r + L V/(2r))^2  -> WAIT! Check degree-s angular factor of mu!
    # Woodhouse (1980) / Dahlen & Tromp (1998) Table 9.1 (exact!):
    #   R_mu^(s) = (1/3) (2 U' - (2U - L V)/r)^2  * 1  (isotropic trace-free radial part -> |Y|^2)
    #            + (V' - V/r + U/r)^2             * B1  (r-theta shear -> |nabla_1 Y|^2)
    #            + (V/r)^2                        * (2*B2 - L*B1)?
    # Check using exact identity for |nabla_1 nabla_1 Y + (L/2) Y I_2|^2:
    # Wait: trace-free symmetric surface gradient tensor D_s Y = nabla_1 nabla_1 Y + (L/2) Y I_2!
    # Its squared norm is |nabla_1 nabla_1 Y|^2 - (L^2 / 2) |Y|^2!
    # Check at s=0: B2 = L(L-1), so B2 - L^2/2 = L(L/2 - 1) = L(L-2)/2!
    # Multiply by 2 (from 2 mu e_ij e_ij): 2*(B2 - L^2/2) = L(L-2)!!
    # Check for general s: 2 * (B2 - 0.5 * L * L)? NO! Check trace of (nabla_1 nabla_1 Y): it's -L Y.
    # For |nabla_1 nabla_1 Y + (L/2) Y I_2|^2 = |nabla_1 nabla_1 Y|^2 + L (nabla_1.nabla_1 Y) Y + (L^2/4)(2)|Y|^2
    # = |nabla_1 nabla_1 Y|^2 - (L^2/2)|Y|^2!
    # Integrate against Y_s0: (B2 - L^2/2) * Gamma!
    # Wait: check at s=2: let's verify Woodhouse (1980) exact coefficient for (V/r)^2 numerically by GL quadrature!
    e_rr_dev = dU - U * inv_r + 0.5 * L * V * inv_r
    e_rt = dV - V * inv_r + U * inv_r
    c_vv_mu = 2.0 * B2 - L * L  # Wait: double check against direct GL quadrature below!
    # For s=0: 2*L*(L-1) - L^2 = L^2 - 2L = L*(L-2)! Matches!
    # For s=2, wait: is the cross term between tr(e_h)= -LV/r and e_rr = U' included in (4/3) mu (U' - (2U-LV)/(2r))^2?
    # Yes! Because (U' - f/2)^2 * |Y|^2 already uses |Y|^2, and the horizontal deviator is (V/r) * (nabla_1 nabla_1 Y + (L/2) Y I_2)!
    # So the factor is 2 * (B2 - 0.5 * L^2) = 2*B2 - L^2!
    k_mu = mu * (
        (4.0 / 3.0) * (e_rr_dev * e_rr_dev)
        + B1 * (e_rt * e_rt)
        + c_vv_mu * ((V * inv_r) ** 2)
    )

    # Potential perturbation coupling: 2 rho (U P' + B1 V P / r)
    k_phi = 2.0 * rho * (U * dP + B1 * V * P * inv_r)

    # Local static gravity: rho * [U (gU)' - g U X + B1 g U V / r]
    # Note: (gU)' = g' U + g U', g' = 4 pi G rho - 2 g / r
    dg = 4.0 * math.pi * G_CONST * rho - 2.0 * g * inv_r
    k_g_loc = rho * (U * (dg * U + g * dU) - g * U * X + B1 * g * U * V * inv_r)

    # Store base integrand times r^2 * norm (units: uHz per unit dlnm per meter)
    r2_norm = r * r * norm
    shells = {
        "h0_50":   (R_CMB, R_CMB + 50.0e3),
        "h0_100":  (R_CMB, R_CMB + 100.0e3),
        "h0_150":  (R_CMB, R_CMB + 150.0e3),
        "h0_200":  (R_CMB, R_CMB + 200.0e3),
        "h0_250":  (R_CMB, R_CMB + 250.0e3),
        "h0_300":  (R_CMB, R_CMB + 300.0e3),
        "h0_391":  (R_CMB, R_CMB + 391.0e3),
        "h391_top": (R_CMB + 391.0e3, A_EARTH),
        "core_100": (R_CMB - 100.0e3, R_CMB),
        "h100_391": (R_CMB + 100.0e3, R_CMB + 391.0e3),
        "fd_deep": (3871.0e3, 5600.0e3),
    }

    def integrate_shell(dens_el, r_lo, r_hi):
        tot = 0.0
        for e in range(n_el):
            ra, rb = mesh["elems"][e][1], mesh["elems"][e][2]
            if rb <= r_lo + 1e-6 or ra >= r_hi - 1e-6:
                continue
            tot += float(mesh["jac"][e] * np.sum(wq * dens_el[e] * r2_norm[e]))
        return tot

    # Non-local static gravity term evaluated exactly for a unit dlnrho shell perturbation!
    # Also compute shell-discontinuity rho' jumps (ICB, CMB, 670, etc.)
    jumps = []
    for e in range(n_el - 1):
        drho_j = rho[e + 1, 0] - rho[e, -1]
        if abs(drho_j) > 1e-6:
            rj = r[e, -1]
            u_j = U[e, -1]
            if v_cmb_choice == "solid":
                v_j = V[e + 1, 0] if mesh["is_fluid"][e] and not mesh["is_fluid"][e + 1] else V[e, -1]
            elif v_cmb_choice == "fluid":
                v_j = V[e, -1] if mesh["is_fluid"][e] and not mesh["is_fluid"][e + 1] else V[e + 1, 0]
            else:
                v_j = 0.5 * (V[e, -1] + V[e + 1, 0])
            jumps.append((rj, drho_j, u_j, v_j))

    # Include the outer free-surface density jump rho(a) -> 0
    jumps.append((mesh["r"][-1, -1], -rho[-1, -1], U[-1, -1], V[-1, -1]))

    def nonlocal_grav_shell(r_lo, r_hi):
        drho_el = np.zeros_like(rho)
        for e in range(n_el):
            ra, rb = mesh["elems"][e][1], mesh["elems"][e][2]
            if ra >= r_lo - 1e-6 and rb <= r_hi + 1e-6:
                drho_el[e] = rho[e]
        Phi, dPhi = solve_poisson_s(mesh, s_deg, drho_el)
        # Bulk integral: -int (2 rho X + rho' U)(U Phi' + (S/2) V Phi / r) r^2 dr
        bulk = -(2.0 * rho * X + mesh["drho"] * U) * (U * dPhi + B_grad * V * Phi * inv_r)
        val = 0.0
        for e in range(n_el):
            val += float(mesh["jac"][e] * np.sum(wq * bulk[e] * r2_norm[e]))
        # Interface jump terms (exact delta function in rho', including r = a)
        for rj, drho_j, u_j, v_j in jumps:
            if abs(rj - A_EARTH) < 1.0:
                phi_j, dphi_j = Phi[-1, -1], dPhi[-1, -1]
                val += -drho_j * u_j * (u_j * dphi_j + B_grad * v_j * phi_j / rj) * (rj * rj * norm)
            else:
                for e in range(n_el - 1):
                    if abs(r[e, -1] - rj) < 1.0:
                        phi_j = Phi[e, -1]
                        dphi_j = dPhi[e, -1]
                        val += -drho_j * u_j * (u_j * dphi_j + B_grad * v_j * phi_j / rj) * (rj * rj * norm)
                        break
        return val

    # Exact partial derivatives w.r.t. undispersed (vs, vp) accounting for different Q_mu, Q_kappa
    log_rat = (2.0 / math.pi) * math.log(max(omega, 1e-12) / Q_REF_OMEGA)
    disp_k = 1.0 + log_rat / mesh["qk"]
    disp_m = np.where(np.isfinite(mesh["qm"]), 1.0 + log_rat / mesh["qm"], 0.0)
    mu_0 = mesh["rho"] * mesh["vs"] ** 2
    vp_mod_0 = mesh["rho"] * mesh["vp"] ** 2
    k_kap_unit = X * X
    k_mu_unit = (4.0 / 3.0) * (e_rr_dev * e_rr_dev) + B1 * (e_rt * e_rt) + c_vv_mu * ((V * inv_r) ** 2)
    k_vs_exact = 2.0 * mu_0 * (disp_m * k_mu_unit - (4.0 / 3.0) * disp_k * k_kap_unit)
    k_vp_exact = 2.0 * vp_mod_0 * disp_k * k_kap_unit

    # Note: for fixed VS, VP: dlnrho = 1 implies dlnkappa = 1, dlnmu = 1
    out = {}
    for sname, (r_lo, r_hi) in shells.items():
        i_ke = integrate_shell(k_ke, r_lo, r_hi)
        i_kap = integrate_shell(k_kap, r_lo, r_hi)
        i_mu = integrate_shell(k_mu, r_lo, r_hi)
        i_phi = integrate_shell(k_phi, r_lo, r_hi)
        i_gloc = integrate_shell(k_g_loc, r_lo, r_hi)
        i_gnl = nonlocal_grav_shell(r_lo, r_hi) if sname in ("h0_50", "h0_100", "h0_150", "h0_200", "h0_250", "h0_300", "h0_391", "h100_391", "core_100", "fd_deep", "h391_top") else 0.0
        out[sname] = dict(
            rho=i_ke + i_kap + i_mu + i_phi + i_gloc + i_gnl,
            rho_no_hyd=i_ke + i_kap + i_mu + i_phi,
            hydgrav=i_gloc + i_gnl,
            phi=i_phi,
            vs=integrate_shell(k_vs_exact, r_lo, r_hi),
            vp=integrate_shell(k_vp_exact, r_lo, r_hi),
        )
    return out


def verify_angular_identities():
    """Independently check the 3 surface harmonic identities (and mu deviator coeff) by Gauss-Legendre quadrature."""
    print("\n=== 1. Surface harmonic identities (exact GL quadrature, s=2) ===")
    s = 2
    S = float(s * (s + 1))
    # GL quadrature on x = cos(theta) in [-1, 1]
    x, w = np.polynomial.legendre.leggauss(120)
    sin_t = np.sqrt(1.0 - x * x)
    # P_2(x) = Y_20 (up to constant; cancels in ratio to Gamma)
    Y20 = 0.5 * (3.0 * x * x - 1.0)
    dY20 = -3.0 * x * sin_t  # d/dtheta Y_20

    max_err = 0.0
    for l in (11, 15, 25, 26):
        L = float(l * (l + 1))
        for m in (0, 2, 5):
            # Associated Legendre P_l^m(x)
            P = lpmv(m, l, x)
            # Compute dP/dtheta = m cot(theta) P - sqrt(...) P_{l}^{m+1}? Use exact formula:
            # sin(theta) dP/dx = (l x P_l^m - (l+m) P_{l-1}^m) / (-sin_t) -> d/dtheta = -(l x P - (l+m) P_{l-1}) / sin_t
            Pm1 = lpmv(m, l - 1, x) if m <= l - 1 else np.zeros_like(x)
            dP_dt = (l * x * P - (l + m) * Pm1) / sin_t  # Note: d/dtheta = -sin(theta) d/dx, and (1-x^2)dP/dx = -l x P + (l+m) P_{l-1}
            # Wait: check m=0, l=1: P=x, Pm1=1 -> (x^2 - 1)/sin = -sin. d/dt(cos t) = -sin t! EXACT!
            Y2 = P * P
            grad_Y2 = dP_dt ** 2 + (m * m) * (P / sin_t) ** 2
            # Second covariant derivative norm squared on unit sphere (for f(theta)*exp(i m phi)):
            # D_tt = d^2 P / dt^2 = -L P - cot(t) dP/dt + (m^2/sin^2 t) P
            # D_pp = cot(t) dP/dt - (m^2/sin^2 t) P
            # D_tp = i m (dP/dt - cot(t) P) / sin(t)
            cot = x / sin_t
            D_tt = -L * P - cot * dP_dt + (m * m / (sin_t * sin_t)) * P
            D_pp = cot * dP_dt - (m * m / (sin_t * sin_t)) * P
            D_tp_abs = m * (dP_dt - cot * P) / sin_t
            hess_Y2 = D_tt ** 2 + D_pp ** 2 + 2.0 * (D_tp_abs ** 2)
            # Deviatoric tensor |D - (tr D / 2) I|^2 = |D|^2 - 0.5*(L P)^2
            dev_Y2 = hess_Y2 - 0.5 * (L * P) ** 2
            # Re(Y* grad Y) . grad Y20 = P * dP_dt * dY20
            cross = P * dP_dt * dY20

            G = float(np.sum(w * Y2 * Y20))
            if abs(G) < 1e-12:
                continue
            r_b1 = float(np.sum(w * grad_Y2 * Y20)) / G
            r_b2 = float(np.sum(w * hess_Y2 * Y20)) / G
            r_dev = float(np.sum(w * (2.0 * dev_Y2) * Y20)) / G
            r_cr = float(np.sum(w * cross * 1.0)) / G

            B1 = L - 0.5 * S
            B2 = (L - 1.0 - 0.5 * S) * B1
            err = max(
                abs(r_b1 - B1) / max(1.0, abs(B1)),
                abs(r_b2 - B2) / max(1.0, abs(B2)),
                abs(r_dev - (2.0 * B2 - L * L)) / max(1.0, abs(2.0 * B2 - L * L)),
                abs(r_cr - 0.5 * S) / max(1.0, 0.5 * S),
            )
            max_err = max(max_err, err)
    print(f"Max relative error across l=(11,15,25,26), m=(0,2,5) for all 4 identities: {max_err:.3e}")
    assert max_err < 1e-11


def main():
    t0 = time.perf_counter()
    verify_angular_identities()

    print("\n=== 2. Build independent isotropic PREM mesh (order-4 GLL) ===")
    mesh = build_mesh(order=4, fine_cmb_km=16.0, coarse_km=120.0, crust_km=12.0)
    print(f"DOFs={mesh['n_tot']}, elems={len(mesh['elems'])}, M={mesh['total_mass']:.5e} kg, I/Ma^2={mesh['moi_factor']:.5f}")
    print(f"g(a)={mesh['g'][-1,-1]:.5f} m/s^2, g(CMB)={mesh['g'][next(e for e,el in enumerate(mesh['elems']) if abs(el[1]-R_CMB)<1),0]:.5f} m/s^2")
    # Quick continuity check across 5600 km
    e5600 = next(e for e, el in enumerate(mesh["elems"]) if abs(el[2] - 5600.0e3) < 1.0)
    dvp = abs(mesh["vp"][e5600 + 1, 0] - mesh["vp"][e5600, -1])
    dvs = abs(mesh["vs"][e5600 + 1, 0] - mesh["vs"][e5600, -1])
    print(f"5600 km jump check: |dVp|={dvp:.3f} m/s, |dVs|={dvs:.3f} m/s")

    # Sanity check 0S2
    s2 = solve_stoneley_dispersed(mesh, 2, 309.28)
    print(f"0S2 = {s2[0]:.3f} uHz (PREM standard ~309.28 uHz)")

    # All 8 Stoneley modes from KDR13
    modes = [
        ("1S11", 11, 2347.58),
        ("1S12", 12, 2555.09),
        ("1S13", 13, 2766.28),
        ("1S14", 14, 2975.83),
        ("2S15", 15, 3240.91),
        ("2S16", 16, 3443.51),
        ("2S25", 25, 5398.30),
        ("3S26", 26, 5620.57),
    ]

    with open("problems/deep-mantle/files/deep-mantle-stoneley-kernel-weights/kernels_summary.json", "r", encoding="utf-8") as f:
        ref = json.load(f)
    ref_map = {m["mode"]: m for m in ref["modes"]}

    print("\n=== 3. All 8 Stoneley modes: frequencies, K2_rho shells, w(100), b*(100) ===")
    print("mode    f_indep    f_author   f_kdr13   I(0-100) I(100-391)   w100   w100_ref   w200   b*(100)  core100  w100_noG")
    rows_G = []
    rows_G_norm = []
    w100_list = []
    max_jump_diff = 0.0
    max_k2_k0_diff = 0.0
    max_fd_err = 0.0

    for name, l, f_kdr in modes:
        out = solve_stoneley_dispersed(mesh, l, f_kdr)
        f_ind = out[0]
        k2 = compute_kernels_and_shells(mesh, l, out, s_deg=2, v_cmb_choice="mean")
        k2_sol = compute_kernels_and_shells(mesh, l, out, s_deg=2, v_cmb_choice="solid")
        k2_flu = compute_kernels_and_shells(mesh, l, out, s_deg=2, v_cmb_choice="fluid")
        k0 = compute_kernels_and_shells(mesh, l, out, s_deg=0, v_cmb_choice="mean")

        rm = ref_map[name]
        f_auth = rm["f_this_uHz"]
        I01 = k2["h0_100"]["rho"]
        I13 = k2["h100_391"]["rho"]
        I03 = k2["h0_391"]["rho"]
        I02 = k2["h0_200"]["rho"]
        w100 = I01 / I03
        w200 = I02 / I03
        w100_ref = rm["shell_integrals_uHz_per_unit_dlnm"]["K2"]["rho_gen_mean"]["h0_100"] / rm["shell_integrals_uHz_per_unit_dlnm"]["K2"]["rho_gen_mean"]["h0_391"]
        bstar = 0.2 * I13 / I01
        w100_noG = k2["h0_100"]["rho_no_hyd"] / k2["h0_391"]["rho_no_hyd"]
        w100_sol = k2_sol["h0_100"]["rho"] / k2_sol["h0_391"]["rho"]
        w100_flu = k2_flu["h0_100"]["rho"] / k2_flu["h0_391"]["rho"]
        max_jump_diff = max(max_jump_diff, abs(w100_sol - w100_flu))
        w100_list.append(w100)
        rows_G.append([I13 / 100.0, I01 / 100.0])
        rows_G_norm.append([I13 / I03, I01 / I03])

        print(f"{name:4s}  {f_ind:9.3f}  {f_auth:9.3f}  {f_kdr:8.2f}   {I01:8.2f}   {I13:8.2f}  {w100:5.3f}     {w100_ref:5.3f}  {w200:5.3f}   {bstar:5.2f}%  {k2['core_100']['rho']:7.2f}    {w100_noG:5.3f}")
        k2_k0_rel = max(
            abs(k0["h0_100"]["rho"] - rm["shell_integrals_uHz_per_unit_dlnm"]["K0"]["rho"]["h0_100"]) / abs(rm["shell_integrals_uHz_per_unit_dlnm"]["K0"]["rho"]["h0_100"]),
            abs(k0["h0_391"]["rho"] - rm["shell_integrals_uHz_per_unit_dlnm"]["K0"]["rho"]["h0_391"]) / abs(rm["shell_integrals_uHz_per_unit_dlnm"]["K0"]["rho"]["h0_391"]),
        )
        max_k2_k0_diff = max(max_k2_k0_diff, k2_k0_rel)

        # Check K0 FD for 3 representative modes (1S11, 2S16, 3S26) to stay <18s CPU
        if name in ("1S11", "2S16", "3S26"):
            eps = 1.0e-3
            for sname, r_lo, r_hi, param in [
                ("h0_100", R_CMB, R_CMB + 100.0e3, "rho"),
                ("h0_100", R_CMB, R_CMB + 100.0e3, "vs"),
                ("h0_100", R_CMB, R_CMB + 100.0e3, "vp"),
                ("core_100", R_CMB - 100.0e3, R_CMB, "rho"),
            ]:
                mask = np.zeros_like(mesh["rho"], dtype=bool)
                for e in range(len(mesh["elems"])):
                    ra, rb = mesh["elems"][e][1], mesh["elems"][e][2]
                    if ra >= r_lo - 1e-6 and rb <= r_hi + 1e-6:
                        mask[e] = True
                sc_p = np.where(mask, 1.0 + eps, 1.0)
                sc_m = np.where(mask, 1.0 - eps, 1.0)
                kw_p = {f"{param}_scale": sc_p}
                kw_m = {f"{param}_scale": sc_m}
                fp = solve_mode_at_omega(mesh, l, f_ind, n_eigs=3, **kw_p)[0]
                fm = solve_mode_at_omega(mesh, l, f_ind, n_eigs=3, **kw_m)[0]
                fd_val = (fp - fm) / (2.0 * eps)
                ker_val = k0[sname][param]
                rel = abs(fd_val - ker_val) / max(abs(ker_val), 1e-9)
                max_fd_err = max(max_fd_err, rel)
                print(f"   FD check {name} {sname} {param}: fd={fd_val:.4f}, K0={ker_val:.4f}, rel={rel:.2e}")

    print(f"\nMax CMB jump sensitivity (solid vs fluid) on w100: {max_jump_diff:.5f}")
    print(f"Max K0 finite-difference rel error (1S11/2S16/3S26): {max_fd_err:.2e}")

    # SVD of 8x2 matrix G (u, b) per 1%
    G_mat = np.array(rows_G)
    U_s, svals, Vt = np.linalg.svd(G_mat, full_matrices=False)
    cond = float(svals[0] / svals[1])
    weak = Vt[1]
    if weak[0] < 0:
        weak = -weak
    rms_weak = float(svals[1] / math.sqrt(8.0))
    print(f"\n=== 4. 8x2 layer separation (d=100 km, uHz per 1%) ===")
    print(f"Singular values: {svals[0]:.4f}, {svals[1]:.4f}; cond = {cond:.2f} (author: 84)")
    print(f"Weakest direction (u, b) = ({weak[0]:+.3f}, {weak[1]:+.3f}), RMS = {rms_weak:.4f} uHz/1% (author: +0.098, -0.995, 0.0506)")

    Gn_mat = np.array(rows_G_norm)
    sn = np.linalg.svd(Gn_mat, compute_uv=False)
    print(f"Normalized G: sv = {sn[0]:.3f}, {sn[1]:.4f}, cond = {sn[0]/sn[1]:.2f} (author: 44.9)")

    print(f"\n=== 5. Topic profile (-0.2% upper / +0.6% bottom 100 km) ===")
    sigs = [g[0] * (-0.2) + g[1] * 0.6 for g in rows_G]
    print("signals (uHz):", [round(x, 3) for x in sigs])
    assert all(x < 0 for x in sigs)
    assert all(0.04 < w < 0.12 for w in w100_list)

    # Also do one fine-mesh check on 1S11 and 3S26
    print("\n=== 6. Fine-mesh convergence check (order-4 GLL, 8 km CMB / 60 km bulk) ===")
    mfine = build_mesh(order=4, fine_cmb_km=8.0, coarse_km=60.0, crust_km=12.0)
    for name, l, f_kdr in [("1S11", 11, 2347.58), ("3S26", 26, 5620.57)]:
        out = solve_stoneley_dispersed(mfine, l, f_kdr)
        k2 = compute_kernels_and_shells(mfine, l, out, s_deg=2, v_cmb_choice="mean")
        w100 = k2["h0_100"]["rho"] / k2["h0_391"]["rho"]
        print(f"  {name} fine: f={out[0]:.3f} uHz, I(0-100)={k2['h0_100']['rho']:.3f}, I(100-391)={k2['h100_391']['rho']:.3f}, w100={w100:.4f}")

    print(f"\nDONE in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
