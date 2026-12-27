"""Canonical scaling of a periodic flat simple foam -> twist omega, metric B, sites, weights.

Follows the proof in the record step by step (it does not use a power-diagram fit):
  1. facet planes (Newell normal), cell volumes (orientation check);
  2. at every edge: the three oriented facet normals, their 1-dim null vector
     lambda_12 n_12 + lambda_23 n_23 + lambda_31 n_31 = 0  (and the sine rule);
  3. log lambda_f + omega . s solved by least squares over all edges: the residual tests
     the consistency proved in Lemma 3, omega is the exponential twist excluded in Lemma 6;
  4. gradients g_i and M from g_j + M tau - g_i = lambda_f n_f; B = (M + M^T)/4; comparison
     with the closed form M = sum lambda |F| n n^T / det of kelvin-a15-local (rank.md, sec. 1);
  5. sites p_i = (2B)^-1 g_i, periodic weights w_i, and a vertex-by-vertex check that each
     vertex is B-power-equidistant from its 4 cells and strictly closer to them than to
     every other cell image (all images inside an explicit exclusion radius are enumerated).

Input format: the *_flat.json files of kelvin-flat-tcp / kelvin-curved-tcp
(films: cells [i, j], shift t (j is translated by t), verts [(vertex id, lattice offset)]).
Usage:  python scaling.py FILE.json [FILE.json ...]      python scaling.py --controls A15.json
Needs numpy only.
"""
import sys, json, itertools
import numpy as np


def load(path):
    d = json.load(open(path))
    L = np.array(d['lattice'], float)
    X = np.array(d['vertices_xyz'], float)
    films = [(int(f['cells'][0]), int(f['cells'][1]), np.array(f['shift'], int),
              [(int(v[0]), tuple(int(o) for o in v[1])) for v in f['verts']]) for f in d['films']]
    return dict(name=d.get('name', path), L=L, X=X, n=int(d['cells']), films=films)


def linear_image(foam, A, name):
    """x -> A x applied to vertices and lattice (rows are vectors)."""
    return dict(foam, name=name, L=foam['L'] @ A.T, X=foam['X'] @ A.T)


def cube_tiling():
    o = (0, 0, 0)
    films = []
    for ax in range(3):
        e = [np.eye(3, dtype=int)[k] for k in range(3)]
        a, b = e[(ax + 1) % 3], e[(ax + 2) % 3]
        t = e[ax]
        quad = [tuple(t), tuple(t + a), tuple(t + a + b), tuple(t + b)]
        films.append((0, 0, t, [(0, q) for q in quad]))
    return dict(name='cube tiling (non-simple control)', L=np.eye(3), X=np.zeros((1, 3)), n=1, films=films)


def analyse(foam, perturb_edge=None, verbose=True):
    L, X, n, films = foam['L'], foam['X'], foam['n'], foam['films']
    out = dict(name=foam['name'], n=n, films=len(films))
    pos = lambda g, o: X[g] + np.array(o) @ L
    # 1. planes
    nrm, dd, area, plan = [], [], [], 0.0
    for (i, j, t, vl) in films:
        P = np.array([pos(g, o) for g, o in vl])
        N = sum(np.cross(P[k], P[(k + 1) % len(P)]) for k in range(len(P)))
        a = np.linalg.norm(N) / 2
        nv = N / np.linalg.norm(N)
        c = P.mean(0)
        nrm.append(nv); dd.append(nv @ c); area.append(a)
        plan = max(plan, np.abs(P @ nv - nv @ c).max())
    nrm, dd, area = np.array(nrm), np.array(dd), np.array(area)
    vol = np.zeros(n)
    for f, (i, j, t, vl) in enumerate(films):
        vol[i] += area[f] * dd[f] / 3
        vol[j] -= area[f] * (dd[f] - nrm[f] @ (t @ L)) / 3
    if np.all(vol < 0):          # films listed with inward normals: flip once, globally
        nrm, dd, vol = -nrm, -dd, -vol
    det = abs(np.linalg.det(L))
    V = det / n
    out.update(planarity=plan, vol_min=vol.min(), vol_rel_spread=(vol.max() - vol.min()) / V,
               vol_sum_minus_det=vol.sum() - det, S=(2 * area.sum() / n) / V ** (2 / 3))
    # 2. edges
    edges = {}
    for f, (i, j, t, vl) in enumerate(films):
        for k in range(len(vl)):
            (g1, o1), (g2, o2) = vl[k], vl[(k + 1) % len(vl)]
            c1 = (g1, g2, tuple(np.subtract(o2, o1))), tuple(-np.array(o1))
            c2 = (g2, g1, tuple(np.subtract(o1, o2))), tuple(-np.array(o2))
            key, s = min(c1, c2)
            edges.setdefault(key, []).append((f, np.array(s)))
    degs = sorted({len(v) for v in edges.values()})
    out['edge_degrees'] = degs
    if degs != [3]:
        # null-space dimension of the oriented normals at a non-simple edge
        key, occ = next((k, v) for k, v in edges.items() if len(v) != 3)
        M = np.array([nrm[f] for f, s in occ]).T
        sv = np.linalg.svd(M, compute_uv=False)
        out['non_simple'] = f'edge with {len(occ)} films; rank of normals {int((sv > 1e-12).sum())}, ' \
                            f'so the relation sum lambda n = 0 has a {len(occ) - int((sv > 1e-12).sum())}-dim solution space'
        return out
    rows, rhs, sine_err, minlam, nullgap = [], [], 0.0, np.inf, 0.0
    nf = len(films)
    for ei, (key, occ) in enumerate(edges.items()):
        inst = []
        for f, s in occ:
            i, j, t, _ = films[f]
            inst.append(((i, tuple(s)), (j, tuple(t + s)), f, s))
        c1, c2, f0, s0 = inst[0]
        rest = inst[1:]
        a = next(x for x in rest if c2 in x[:2]); b = next(x for x in rest if x is not a)
        c3 = a[1] if a[0] == c2 else a[0]
        assert c1 in b[:2] and c3 in b[:2], 'edge cells do not form a triangle'
        cyc = [(f0, s0, 1.0), (a[2], a[3], 1.0 if a[0] == c2 else -1.0), (b[2], b[3], 1.0 if b[0] == c3 else -1.0)]
        Nm = np.array([sg * nrm[f] for f, s, sg in cyc]).T
        U, sv, Vt = np.linalg.svd(Nm)
        lam = Vt[-1] * np.sign(Vt[-1].sum())
        nullgap = max(nullgap, sv[2] / sv[1])
        minlam = min(minlam, lam.min() / lam.max())
        # sine rule: lambda_12 : lambda_23 : lambda_31 = sin(alpha_3) : sin(alpha_1) : sin(alpha_2)
        n12, n23, n31 = Nm.T
        al3 = np.pi - np.arccos(np.clip(-n23 @ n31, -1, 1))
        al1 = np.pi - np.arccos(np.clip(-n31 @ n12, -1, 1))
        al2 = np.pi - np.arccos(np.clip(-n12 @ n23, -1, 1))
        sn = np.array([np.sin(al3), np.sin(al1), np.sin(al2)])
        sine_err = max(sine_err, np.abs(sn / sn.sum() - lam / lam.sum()).max())
        if perturb_edge is not None and ei == 0:
            lam = lam * np.array([1 + perturb_edge, 1, 1])
        for (fa, sa, _), (fb, sb, _), la, lb in ((cyc[0], cyc[1], lam[0], lam[1]), (cyc[1], cyc[2], lam[1], lam[2])):
            r = np.zeros(nf + 3)
            r[fa] += 1; r[fb] -= 1; r[nf:] += sa - sb
            rows.append(r); rhs.append(np.log(la) - np.log(lb))
    out.update(edges=len(edges), normals_null_gap=nullgap, lambda_min_ratio=minlam, sine_rule_err=sine_err)
    A = np.array(rows); r = np.array(rhs)
    A = np.vstack([A, np.eye(nf + 3)[0]]); r = np.append(r, 0.0)       # gauge log lambda_0 = 0
    sol, *_ = np.linalg.lstsq(A, r, rcond=None)
    out['scaling_rank'] = int(np.linalg.matrix_rank(A, tol=1e-9)); out['scaling_unknowns'] = nf + 3
    out['scaling_residual'] = np.abs(A @ sol - r).max()
    out['omega'] = sol[nf:].tolist()
    lamf = np.exp(sol[:nf])
    out['lambda_spread'] = lamf.max() / lamf.min()
    # 4. gradients and M
    rows, rhs = [], []
    for f, (i, j, t, vl) in enumerate(films):
        tau = t @ L
        for k in range(3):
            r_ = np.zeros(3 * n + 9)
            r_[3 * j + k] += 1; r_[3 * i + k] -= 1
            r_[3 * n + 3 * k: 3 * n + 3 * k + 3] = tau
            rows.append(r_); rhs.append(lamf[f] * nrm[f][k])
    for k in range(3):
        r_ = np.zeros(3 * n + 9); r_[k] = 1; rows.append(r_); rhs.append(0.0)
    A = np.array(rows); r = np.array(rhs)
    sol, *_ = np.linalg.lstsq(A, r, rcond=None)
    out['gradient_rank'] = int(np.linalg.matrix_rank(A, tol=1e-9)); out['gradient_unknowns'] = 3 * n + 9
    out['gradient_residual'] = np.abs(A @ sol - r).max() / np.abs(r).max()
    g = sol[:3 * n].reshape(n, 3)
    M = sol[3 * n:].reshape(3, 3)
    out['M_asym'] = np.linalg.norm(M - M.T) / np.linalg.norm(M)
    B = (M + M.T) / 4
    ev = np.linalg.eigvalsh(B)
    out['B_eigs_over_max'] = (ev / ev.max()).tolist()
    out['B_over_B33'] = (B / B[2, 2]).tolist()
    # 5. sites, weights, vertex check
    p = np.linalg.solve(2 * B, g.T).T
    rows, rhs = [], []
    for f, (i, j, t, vl) in enumerate(films):
        q = p[j] + t @ L
        r_ = np.zeros(n + 3); r_[i] += 1; r_[j] -= 1; r_[n:] = lamf[f] * nrm[f]
        rows.append(r_); rhs.append(lamf[f] * dd[f] - (q @ B @ q - p[i] @ B @ p[i]))
    r_ = np.zeros(n + 3); r_[0] = 1; rows.append(r_); rhs.append(0.0)
    A = np.array(rows); r = np.array(rhs)
    sol, *_ = np.linalg.lstsq(A, r, rcond=None)
    out['weight_residual'] = np.abs(A @ sol - r).max() / (np.abs(lamf * dd).max())
    w = sol[:n]; p = p + sol[n:]
    inc = {}
    for f, (i, j, t, vl) in enumerate(films):
        for gid, o in vl:
            inc.setdefault(gid, set()).update({(i, tuple(-np.array(o))), (j, tuple(t - np.array(o)))})
    out['vertex_cell_counts'] = sorted({len(v) for v in inc.values()})
    # dainuofei's closed form (kelvin-a15-local, rank.md eq. for M): M = sum_f lambda_f |F| n n^T / det
    Mf = sum(lamf[f] * area[f] * np.outer(nrm[f], nrm[f]) for f in range(nf)) / det
    out['M_closed_form_rel_diff'] = np.linalg.norm(Mf - M) / np.linalg.norm(M)
    # exhaustive vertex check: an image (k, s) has power >= lmin |y|^2 - w_max, so every image with
    # power <= m + H lies in the ball |y| <= R, R^2 = (m + H + w_max) / lmin; all lattice points of that
    # ball are enumerated from the bound |c_a - c0_a| <= R |Linv[:, a]| on lattice coordinates.
    Linv = np.linalg.inv(L)
    lmin = np.linalg.eigvalsh(B).min()
    scale = np.abs(np.linalg.eigvalsh(B)).max() * V ** (2 / 3)     # per-bubble volume V = det / n
    H = scale                                                        # gaps are reported up to 1 (normalised)
    colnorm = np.linalg.norm(Linv, axis=0)
    spread, gap, maxbox = 0.0, np.inf, 0
    for gid, cells in inc.items():
        x = X[gid]
        own = [((x - p[k] - np.array(s) @ L) @ B @ (x - p[k] - np.array(s) @ L) - w[k]) for k, s in cells]
        m = min(own); spread = max(spread, (max(own) - m) / scale)
        R = np.sqrt(max(m + H + w.max(), 0.0) / lmin)
        best_other = m + H
        for k in range(n):
            c0 = (x - p[k]) @ Linv
            lo = np.floor(c0 - R * colnorm).astype(int); hi = np.ceil(c0 + R * colnorm).astype(int)
            maxbox = max(maxbox, int((hi - lo).max()))
            S = np.array(list(itertools.product(*[range(a, b + 1) for a, b in zip(lo, hi)])))
            Y = x - p[k] - S @ L
            pw = np.einsum('ij,jk,ik->i', Y, B, Y) - w[k]
            for idx in np.nonzero(pw < best_other)[0]:
                if pw[idx] < best_other and (k, tuple(int(u) for u in S[idx])) not in cells:
                    best_other = pw[idx]
        gap = min(gap, (best_other - m) / scale)
    out['vertex_power_spread'] = spread
    out['vertex_power_gap'] = gap       # min over all images (capped at 1); gap > 0 together with spread ~ 0, planar faces and simple incidences means T is the B-power diagram
    out['vertex_search_max_box'] = maxbox
    return out


def show(o):
    print(json.dumps(o, default=float))
    sys.stdout.flush()


if __name__ == '__main__':
    args = sys.argv[1:]
    if args and args[0] == '--controls':
        a15 = load(args[1])
        show(analyse(cube_tiling()))
        St = np.diag([1, 1, 1.1]); Sh = np.array([[1, 0, 0.15], [0, 1, 0], [0, 0, 1.0]])
        for A, nm in ((St, 'A15 stretched diag(1,1,1.1)'), (Sh, 'A15 sheared x += 0.15 z')):
            o = analyse(linear_image(a15, A, nm))
            Ai = np.linalg.inv(A)
            pred = Ai.T @ Ai
            o['B_predicted_over_B33'] = (pred / pred[2, 2]).tolist()
            show(o)
        o = analyse(a15, perturb_edge=1e-3); o['name'] = 'A15 with one edge ratio changed by 1e-3'
        show(o)
        rng = np.random.default_rng(1)
        jit = dict(a15, name='A15 with vertices jittered by 1e-4 (non-planar faces)',
                   X=a15['X'] + 1e-4 * rng.standard_normal(a15['X'].shape))
        show(analyse(jit))
    else:
        for pth in args:
            show(analyse(load(pth)))
