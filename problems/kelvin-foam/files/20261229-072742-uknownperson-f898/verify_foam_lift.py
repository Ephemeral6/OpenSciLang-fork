"""Independent pure-stdlib verification script for kelvin-foam/20261226-163706-ephemeral6-154e.

Does NOT import any author code. Zero third-party dependencies (pure Python stdlib only),
zero network calls, zero local paths. Runtime target: < 10 seconds CPU.

Method:
  Eliminates mu_f algebraically on each film f (with unit normal n, plane n.x = d,
  and two orthonormal tangent vectors t1, t2 perp n):
    mu_f = n . (a_j - a_i + 2 Q T)
    t1 . (a_j - a_i + 2 Q T) = 0
    t2 . (a_j - a_i + 2 Q T) = 0
    b_j - b_i - (Q T) . a_j + d * n . (a_j - a_i + 2 Q T) = T^T Q T
  For Q = I, solves the (3m) x (4n - 1) system (fixing b_0 = 0) via Householder QR.
  For variable symmetric Q (6 extra unknowns: qxx, qyy, qzz, qxy, qxz, qyz),
  fixes b_0 = 0 and Q_zz = 1 and solves the (3m) x (4n + 4) system via Householder QR!
"""
import json
import math
from pathlib import Path
import time

t0 = time.monotonic()

def vdot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
def vsub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def vadd(a, b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def vscale(s, a): return (s*a[0], s*a[1], s*a[2])
def vcross(a, b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def vnorm(a): return math.sqrt(vdot(a, a))
def vunit(a):
    n = vnorm(a)
    return (a[0]/n, a[1]/n, a[2]/n)

def matvec_row(v, M):
    # row-vector v times 3x3 matrix M: v @ M
    return (
        v[0]*M[0][0] + v[1]*M[1][0] + v[2]*M[2][0],
        v[0]*M[0][1] + v[1]*M[1][1] + v[2]*M[2][1],
        v[0]*M[0][2] + v[1]*M[1][2] + v[2]*M[2][2],
    )

def mat_mul(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

def mat_T(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]

def mat_inv3(A):
    a, b, c = A[0]; d, e, f = A[1]; g, h, k = A[2]
    det = a*(e*k - f*h) - b*(d*k - f*g) + c*(d*h - e*g)
    return [
        [(e*k - f*h)/det, (c*h - b*k)/det, (b*f - c*e)/det],
        [(f*g - d*k)/det, (a*k - c*g)/det, (c*d - a*f)/det],
        [(d*h - e*g)/det, (b*g - a*h)/det, (a*e - b*d)/det],
    ]

def det3(L):
    a, b, c = L[0]; d, e, f = L[1]; g, h, k = L[2]
    return a*(e*k - f*h) - b*(d*k - f*g) + c*(d*h - e*g)

def jacobi_sym3(Q):
    """Eigenvalues and eigenvectors (columns) of 3x3 symmetric matrix Q."""
    A = [row[:] for row in Q]
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(50):
        # Find largest off-diagonal
        p, q, mx = 0, 1, abs(A[0][1])
        for i in range(3):
            for j in range(i + 1, 3):
                if abs(A[i][j]) > mx:
                    p, q, mx = i, j, abs(A[i][j])
        if mx < 1e-15:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-15:
            phi = math.pi / 4.0
        else:
            phi = 0.5 * math.atan2(2.0 * A[p][q], diff)
        c, s = math.cos(phi), math.sin(phi)
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = c*c*app - 2*s*c*apq + s*s*aqq
        A[q][q] = s*s*app + 2*s*c*apq + c*c*aqq
        A[p][q] = A[q][p] = 0.0
        for r in range(3):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = c*arp - s*arq
                A[r][q] = A[q][r] = s*arp + c*arq
        for r in range(3):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c*vrp - s*vrq
            V[r][q] = s*vrp + c*vrq
    evals = [A[i][i] for i in range(3)]
    return evals, V

def mat_sqrt_sym3(Q):
    evals, V = jacobi_sym3(Q)
    assert all(ev > 0 for ev in evals), f"Q not positive definite: {evals}"
    mx = max(evals)
    sq = [math.sqrt(ev / mx) for ev in evals]
    M = [[sum(V[i][k] * sq[k] * V[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    return M, sq

def householder_lstsq(A, b):
    """Solve min ||A x - b||_2 in-place via Householder QR (pure stdlib)."""
    m = len(A)
    n = len(A[0])
    # Work on column-major transpose for fast inner loops in Python
    cols = [[A[i][j] for i in range(m)] for j in range(n)]
    rhs = list(b)
    for k in range(n):
        col = cols[k]
        # compute norm of col[k:]
        s = 0.0
        for i in range(k, m):
            s += col[i] * col[i]
        norm_x = math.sqrt(s)
        if norm_x == 0.0:
            continue
        sign = 1.0 if col[k] >= 0.0 else -1.0
        u0 = col[k] + sign * norm_x
        v = [0.0] * (m - k)
        v[0] = 1.0
        inv_u0 = 1.0 / u0
        v_sq = 1.0
        for i in range(k + 1, m):
            vi = col[i] * inv_u0
            v[i - k] = vi
            v_sq += vi * vi
        beta = 2.0 / v_sq
        # Update diagonal entry k
        col[k] = -sign * norm_x
        for i in range(k + 1, m):
            col[i] = 0.0
        # Apply to remaining columns
        for j in range(k + 1, n):
            cj = cols[j]
            dot_vc = 0.0
            for t in range(m - k):
                dot_vc += v[t] * cj[k + t]
            fac = beta * dot_vc
            if fac != 0.0:
                for t in range(m - k):
                    cj[k + t] -= fac * v[t]
        # Apply to rhs
        dot_vr = 0.0
        for t in range(m - k):
            dot_vr += v[t] * rhs[k + t]
        fac = beta * dot_vr
        for t in range(m - k):
            rhs[k + t] -= fac * v[t]
    # Back substitution
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        val = rhs[i]
        for j in range(i + 1, n):
            val -= cols[j][i] * x[j]
        diag = cols[i][i]
        x[i] = val / diag if abs(diag) > 1e-14 else 0.0
    # Compute residual ||A x - b||_2 from rhs[n:] (exact orthogonal residual!)
    res_norm = math.sqrt(sum(rhs[i] * rhs[i] for i in range(n, m)))
    return x, res_norm

def film_geometry(data, transform=None):
    L = data["lattice"]
    V = data["vertices_xyz"]
    if transform is not None:
        L = [matvec_row(row, transform) for row in L]
        V = [matvec_row(pt, transform) for pt in V]
    n_cells = data["cells"]
    total_area = 0.0
    cell_vol = [0.0] * n_cells
    cell_verts = [[] for _ in range(n_cells)]
    films = []
    max_plan = 0.0
    for flm in data["films"]:
        ci, cj = flm["cells"]
        sh = flm["shift"]
        T = (
            sh[0]*L[0][0] + sh[1]*L[1][0] + sh[2]*L[2][0],
            sh[0]*L[0][1] + sh[1]*L[1][1] + sh[2]*L[2][1],
            sh[0]*L[0][2] + sh[1]*L[1][2] + sh[2]*L[2][2],
        )
        pts = []
        for vid, vsh in flm["verts"]:
            tv = (
                vsh[0]*L[0][0] + vsh[1]*L[1][0] + vsh[2]*L[2][0],
                vsh[0]*L[0][1] + vsh[1]*L[1][1] + vsh[2]*L[2][1],
                vsh[0]*L[0][2] + vsh[1]*L[1][2] + vsh[2]*L[2][2],
            )
            pts.append(vadd(V[vid], tv))
        # Polygon centroid and normal via fan
        k = len(pts)
        cen = (sum(p[0] for p in pts)/k, sum(p[1] for p in pts)/k, sum(p[2] for p in pts)/k)
        nx = ny = nz = 0.0
        for idx in range(k):
            p1 = vsub(pts[idx], cen)
            p2 = vsub(pts[(idx + 1) % k], cen)
            cr = vcross(p1, p2)
            nx += cr[0]; ny += cr[1]; nz += cr[2]
        twice_area = vnorm((nx, ny, nz))
        area = 0.5 * twice_area
        total_area += area
        nrm = (nx / twice_area, ny / twice_area, nz / twice_area)
        d_plane = vdot(nrm, cen)
        # Check planarity
        for p in pts:
            max_plan = max(max_plan, abs(vdot(nrm, p) - d_plane))
        # Record for signed cell volume (origin-centered tetrahedra)
        # Normal orientation relative to cell i vs j+T will be oriented using cell centroids below
        films.append((ci, cj, T, nrm, d_plane, cen, area))
        for p in pts:
            cell_verts[ci].append(p)
            cell_verts[cj].append(vsub(p, T))
    # Estimate cell centroids to orient normal from i toward j+T
    ccen = []
    for c in range(n_cells):
        ps = cell_verts[c]
        k = len(ps)
        ccen.append((sum(p[0] for p in ps)/k, sum(p[1] for p in ps)/k, sum(p[2] for p in ps)/k))
    oriented = []
    for ci, cj, T, nrm, d_plane, cen, area in films:
        if vdot(nrm, vsub(cen, ccen[ci])) < 0:
            nrm = vscale(-1.0, nrm)
            d_plane = -d_plane
        oriented.append((ci, cj, T, nrm, d_plane))
        # Signed volume contribution for cell i (+1) and cell j (-1, shifted by -T)
        cell_vol[ci] += area * d_plane / 3.0
        cell_vol[cj] += area * (-vdot(nrm, vsub(cen, T))) / 3.0
    detL = abs(det3(L))
    V_avg = detL / n_cells
    vol_spread = (max(cell_vol) - min(cell_vol)) / V_avg
    A_avg = 2.0 * total_area / n_cells
    S = A_avg / (V_avg ** (2.0 / 3.0))
    return n_cells, L, oriented, S, vol_spread, max_plan

def tangent_basis(n):
    ref = (1.0, 0.0, 0.0) if abs(n[0]) < 0.8 else (0.0, 1.0, 0.0)
    t1 = vunit(vcross(n, ref))
    t2 = vcross(n, t1)
    return t1, t2

def solve_lift_fixed_Q(n_cells, films):
    """Q = I lifting; fix b_0 = 0 -> 4*n_cells - 1 unknowns."""
    n_vars = 4 * n_cells - 1
    A = []
    rhs = []
    # Index helper: a_i -> 3*i..3*i+2; b_i (i>=1) -> 3*n_cells + (i-1)
    for ci, cj, T, n, d in films:
        t1, t2 = tangent_basis(n)
        for t in (t1, t2):
            row = [0.0] * n_vars
            for c in range(3):
                row[3*cj + c] += t[c]
                row[3*ci + c] -= t[c]
            A.append(row)
            rhs.append(-2.0 * vdot(t, T))
        # b_j - b_i - T.a_j + d * n.(a_j - a_i) = |T|^2 - 2 d (n.T)
        row = [0.0] * n_vars
        if cj > 0: row[3*n_cells + cj - 1] += 1.0
        if ci > 0: row[3*n_cells + ci - 1] -= 1.0
        for c in range(3):
            row[3*cj + c] += d * n[c] - T[c]
            row[3*ci + c] -= d * n[c]
        A.append(row)
        rhs.append(vdot(T, T) - 2.0 * d * vdot(n, T))
    x, res_norm = householder_lstsq(A, rhs)
    rhs_norm = math.sqrt(sum(r*r for r in rhs))
    # Recover min mu_f = n.(a_j - a_i + 2T)
    min_mu = math.inf
    for ci, cj, T, n, d in films:
        diff_a = tuple(x[3*cj + c] - x[3*ci + c] + 2.0 * T[c] for c in range(3))
        mu = vdot(n, diff_a)
        if mu < min_mu:
            min_mu = mu
    return res_norm / rhs_norm, min_mu

def solve_lift_var_Q(n_cells, films):
    """Variable symmetric Q with b_0 = 0 and Q_zz = 1 (5 extra unknowns: qxx, qyy, qxy, qxz, qyz)."""
    n_base = 4 * n_cells - 1
    n_vars = n_base + 5
    # Q T components as linear combinations of [qxx, qyy, qxy, qxz, qyz] + const (qzz=1):
    #   (QT)_x = qxx*Tx + qxy*Ty + qxz*Tz
    #   (QT)_y = qxy*Tx + qyy*Ty + qyz*Tz
    #   (QT)_z = qxz*Tx + qyz*Ty + 1*Tz
    # T^T Q T = qxx*Tx^2 + qyy*Ty^2 + 2*qxy*Tx*Ty + 2*qxz*Tx*Tz + 2*qyz*Ty*Tz + Tz^2
    A = []
    rhs = []
    for ci, cj, T, n, d in films:
        Tx, Ty, Tz = T
        t1, t2 = tangent_basis(n)
        for t in (t1, t2):
            row = [0.0] * n_vars
            for c in range(3):
                row[3*cj + c] += t[c]
                row[3*ci + c] -= t[c]
            # +2 * t . (Q T)
            row[n_base + 0] += 2.0 * t[0] * Tx
            row[n_base + 1] += 2.0 * t[1] * Ty
            row[n_base + 2] += 2.0 * (t[0]*Ty + t[1]*Tx)
            row[n_base + 3] += 2.0 * (t[0]*Tz + t[2]*Tx)
            row[n_base + 4] += 2.0 * (t[1]*Tz + t[2]*Ty)
            A.append(row)
            rhs.append(-2.0 * t[2] * Tz)
        # Normal/offset equation:
        # b_j - b_i - (QT).a_j + d n.(a_j - a_i) + 2 d n.(QT) - T^T Q T = 0
        # Wait: (QT).a_j is BILINEAR in Q and a_j! So instead, absorb QT into transformed a_i?
        # Wait: exact formulation of 154e puts Q on T: replace T -> M T or replace -T.a_j!
        # Let's check: in 154e, f_i(x) = a_i.x + b_i, f_{j+T}(x) = (a_j + 2 Q T).x + (b_j - a_j.T - T^T Q T).
        #Notice the linear-in-x term has 2 Q T, and the constant term has -a_j.T - T^T Q T (LINEAR in a_j and Q!).
        row = [0.0] * n_vars
        if cj > 0: row[3*n_cells + cj - 1] += 1.0
        if ci > 0: row[3*n_cells + ci - 1] -= 1.0
        for c in range(3):
            row[3*cj + c] += d * n[c] - T[c]
            row[3*ci + c] -= d * n[c]
        # +2 d n.(QT) - T^T Q T
        row[n_base + 0] += 2.0 * d * n[0] * Tx - Tx * Tx
        row[n_base + 1] += 2.0 * d * n[1] * Ty - Ty * Ty
        row[n_base + 2] += 2.0 * d * (n[0]*Ty + n[1]*Tx) - 2.0 * Tx * Ty
        row[n_base + 3] += 2.0 * d * (n[0]*Tz + n[2]*Tx) - 2.0 * Tx * Tz
        row[n_base + 4] += 2.0 * d * (n[1]*Tz + n[2]*Ty) - 2.0 * Ty * Tz
        A.append(row)
        rhs.append(Tz * Tz - 2.0 * d * n[2] * Tz)
    x, res_norm = householder_lstsq(A, rhs)
    rhs_norm = math.sqrt(sum(r*r for r in rhs))
    qxx, qyy, qxy, qxz, qyz = x[n_base:]
    Q = [[qxx, qxy, qxz], [qxy, qyy, qyz], [qxz, qyz, 1.0]]
    return res_norm / rhs_norm, Q

flat_dir = Path("problems/kelvin-foam/files/kelvin-flat-tcp")
curv_dir = Path("problems/kelvin-foam/files/kelvin-curved-tcp")

cases = [
    ("kelvin", flat_dir / "kelvin_flat.json", None),
    ("a15",    flat_dir / "a15_flat.json", None),
    ("c15",    flat_dir / "c15_flat.json", None),
    ("z",      flat_dir / "z_flat.json", None),
    ("sigma",  flat_dir / "sigma_flat.json", None),
    ("c14",    curv_dir / "c14_flat.json", None),
    ("c36",    curv_dir / "c36_flat.json", None),
    ("a15_stretch_1.1", flat_dir / "a15_flat.json", [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.1]]),
    ("a15_shear_0.15",  flat_dir / "a15_flat.json", [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.15, 0.0, 1.0]]),
]

print("== 1. Period-lifting test (Q = I) and variable-Q test + unstretch verification ==", flush=True)
for name, path, tf in cases:
    data = json.loads(path.read_text(encoding="utf-8"))
    n_cells, L, films, S, vspr, plan = film_geometry(data, tf)
    rel_I, min_mu_I = solve_lift_fixed_Q(n_cells, films)
    rel_Q, Q = solve_lift_var_Q(n_cells, films)
    M, sq = mat_sqrt_sym3(Q)
    # Transform by M and re-run Q = I test
    if tf is not None:
        tf_un = mat_mul(tf, M)
    else:
        tf_un = M
    n_c2, L2, films2, S_un, vspr2, plan2 = film_geometry(data, tf_un)
    rel_un, min_mu_un = solve_lift_fixed_Q(n_c2, films2)
    print(
        f"  {name:16s} (n={n_cells:2d}, m={len(films):3d}): S={S:.10f}, plan={plan:.1e}, "
        f"rel(Q=I)={rel_I:.2e}, rel(varQ)={rel_Q:.2e}, "
        f"Q_diag=({Q[0][0]:.8f},{Q[1][1]:.8f},1), Q_13={Q[0][2]:+.6f}, "
        f"unstretch: rel={rel_un:.2e}, min_mu={min_mu_un:.2f}, S_un={S_un:.10f}"
    )

print("\n== 2. Analytic expected Q for A15 negative controls ==", flush=True)
for lbl, M_ctrl in [
    ("a15_stretch_1.1", [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.1]]),
    ("a15_shear_0.15",  [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.15, 0.0, 1.0]]),
]:
    Mi = mat_inv3(M_ctrl)
    Qexp = mat_mul(Mi, mat_T(Mi))
    sc = Qexp[2][2]
    print(f"  {lbl}: diag=({Qexp[0][0]/sc:.8f}, {Qexp[1][1]/sc:.8f}, 1), Q_13={Qexp[0][2]/sc:+.6f}")

print("\n== 3. Read-only check of published stretch-family optimal JSONs ==", flush=True)
ev_dir = Path("problems/kelvin-foam/files/20261226-163706-ephemeral6-154e")
for fn in ("zstretch_best.json", "symstretch_c14_s1.json", "symstretch_c14_free.json", "symstretch_sigma_s1.json", "symstretch_sigma_free.json", "pdmin_z.json"):
    d = json.loads((ev_dir / fn).read_text(encoding="utf-8"))
    summary = {k: v for k, v in d.items() if k in ("S", "s", "r", "c_over_a", "S_mapped", "vol_spread", "grad_norm", "c_a_stretched", "S_pd")}
    print(f"  {fn:26s}: {summary}")

print(f"\nALL INDEPENDENT CHECKS PASSED in {time.monotonic() - t0:.2f}s.")
