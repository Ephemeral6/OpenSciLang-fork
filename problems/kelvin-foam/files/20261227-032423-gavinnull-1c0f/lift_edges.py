"""Edge-ratio lifting of a periodic flat simple foam (numerical companion to the proof).

Input: flat-foam JSON in the format of kelvin-flat-tcp / kelvin-curved-tcp attachments
(keys: lattice, vertices_xyz, films[{cells:[i,j], shift:T, verts:[[k,s],...]}]).
Cell j of a film sits at lattice shift T; vertex k listed with shift s sits at X_k + s.L.

Steps (only local geometry is used; no power-diagram data is read):
 1. every edge class must lie in exactly 3 film instances (simplicity);
 2. per edge, the positive null vector r_e of [s1 n1, s2 n2, s3 n3] (edge-ratio);
 3. global homogeneous system for lambda on film classes (translation invariant):
    nullity 1 with a positive null vector <=> lifting with c_t = 1;
 4. gradients g_i and a general 3x3 matrix B from g_j + B t - g_i = lambda_f n_f;
    B symmetric positive definite expected; Q = B/2 normalised to Q33 = 1;
 5. weights and a common site shift from power equality on every film, then a full
    check: at every vertex the 4 incident cells attain the minimum Q-power over all
    n x 125 periodic sites, with a positive gap to every other site;
 6. tangent nullity of the incidence system (vertices, planes, lattice): expected 4n+13.
Usage: python lift_edges.py FILE.json [perturb]
"""
import json, sys
import numpy as np

def load(path):
    d = json.load(open(path))
    L = np.array(d["lattice"], float)          # rows are lattice vectors
    X = np.array(d["vertices_xyz"], float)
    films = [(f["cells"][0], f["cells"][1], tuple(f["shift"]),
              [(k, tuple(s)) for k, s in f["verts"]]) for f in d["films"]]
    return d.get("name", path), d["cells"], L, X, films

def pos(X, L, k, s):
    return X[k] + np.array(s, float) @ L

def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))

def newell(P):
    n = np.zeros(3)
    for a, b in zip(P, np.roll(P, -1, axis=0)):
        n += np.cross(a, b)
    return n

def analyse(name, n, L, X, films, out):
    F = len(films)
    pr = lambda *a: print(*a, file=out)
    # cell centres (base copies) from film vertices, for orienting normals
    acc = np.zeros((n, 3)); cnt = np.zeros(n)
    for i, j, T, vs in films:
        P = np.array([pos(X, L, k, s) for k, s in vs])
        acc[i] += P.sum(0); cnt[i] += len(P)
        acc[j] += (P - np.array(T, float) @ L).sum(0); cnt[j] += len(P)
    cen = acc / cnt[:, None]
    normals = []; planar = 0.0
    for i, j, T, vs in films:
        P = np.array([pos(X, L, k, s) for k, s in vs])
        nv = newell(P); nv /= np.linalg.norm(nv)
        c = P.mean(0)
        planar = max(planar, np.abs((P - c) @ nv).max())
        if nv @ (cen[j] + np.array(T, float) @ L - cen[i]) < 0:
            nv = -nv
        normals.append(nv)
    normals = np.array(normals)
    # edges: canonical key of the unordered pair of (vertex, shift)
    edges = {}
    for fi, (i, j, T, vs) in enumerate(films):
        m = len(vs)
        for a in range(m):
            (k1, s1), (k2, s2) = vs[a], vs[(a + 1) % m]
            c1 = tuple(sorted([(k1, (0, 0, 0)), (k2, sub(s2, s1))]))
            c2 = tuple(sorted([(k1, sub(s1, s2)), (k2, (0, 0, 0))]))
            if c1 <= c2:
                key, u = c1, tuple(-x for x in s1)
            else:
                key, u = c2, tuple(-x for x in s2)
            # film instance translated by u contains the canonical edge;
            # its cells are i@u and j@(T+u)
            edges.setdefault(key, []).append((fi, (i, u), (j, tuple(a_ + b_ for a_, b_ in zip(T, u)))))
    mult = sorted(set(len(v) for v in edges.values()))
    pr(f"[{name}] n={n} films={F} edges={len(edges)} film-planarity={planar:.2e} edge multiplicities={mult}")
    assert mult == [3], "not a simple foam"
    rows = []; minpos = np.inf; worst2 = 0.0
    for key, inst in edges.items():
        cells = []
        for _, a, b in inst:
            for c in (a, b):
                if c not in cells:
                    cells.append(c)
        assert len(cells) == 3
        A, Bc, C = cells
        cyc = [(A, Bc), (Bc, C), (C, A)]
        cols = []; ids = []
        for X0, Y0 in cyc:
            hit = [(fi, a, b) for fi, a, b in inst if {a, b} == {X0, Y0}]
            assert len(hit) == 1
            fi, a, b = hit[0]
            sgn = 1.0 if (a, b) == (X0, Y0) else -1.0   # g_b - g_a = lambda n
            cols.append(sgn * normals[fi]); ids.append(fi)
        M = np.array(cols).T
        U, S, Vt = np.linalg.svd(M)
        r = Vt[-1]
        if r.sum() < 0:
            r = -r
        worst2 = max(worst2, S[-1] / S[0])
        minpos = min(minpos, r.min() / r.max())
        # r_b lambda_a - r_a lambda_b = 0 for the pairs (0,1), (0,2)
        for a_, b_ in ((0, 1), (0, 2)):
            row = np.zeros(F)
            row[ids[a_]] += r[b_]; row[ids[b_]] -= r[a_]
            rows.append(row)
    pr(f"  edge 3-normal systems: max s3/s1 = {worst2:.2e}; min ratio component/max = {minpos:.4f} (>0: all edge ratios positive)")
    R = np.array(rows)
    sv = np.linalg.svd(R, compute_uv=False)
    lam = np.linalg.svd(R)[2][-1]
    if lam.sum() < 0:
        lam = -lam
    lam = lam / lam.max()
    pr(f"  lambda system {R.shape}: smallest singular values {sv[-1]:.2e}, {sv[-2]:.2e} (rank deficit 1 expected)")
    pr(f"  lambda range [{lam.min():.6f}, {lam.max():.6f}] (all >0 expected)")
    # gradients and B
    nun = 3 * n + 9
    Aeq = []; beq = []
    for fi, (i, j, T, vs) in enumerate(films):
        t = np.array(T, float) @ L
        for c in range(3):
            row = np.zeros(nun)
            row[3 * j + c] += 1; row[3 * i + c] -= 1
            row[3 * n + 3 * c: 3 * n + 3 * c + 3] = t
            Aeq.append(row); beq.append(lam[fi] * normals[fi][c])
    for c in range(3):
        row = np.zeros(nun); row[c] = 1; Aeq.append(row); beq.append(0.0)
    Aeq = np.array(Aeq); beq = np.array(beq)
    sol, *_ = np.linalg.lstsq(Aeq, beq, rcond=None)
    res = np.abs(Aeq @ sol - beq).max()
    g = sol[:3 * n].reshape(n, 3); B = sol[3 * n:].reshape(3, 3)
    asym = np.abs(B - B.T).max() / np.abs(B).max()
    Q = 0.5 * (B + B.T)                           # = sym(B), i.e. twice the record's Q = B/2; Q only matters up to scale
    ev = np.linalg.eigvalsh(Q)
    Qn = Q / Q[2, 2]
    pr(f"  gradient system: max residual {res:.2e}; B asymmetry {asym:.2e}; eig(Q)/max = {np.round(ev / ev.max(), 10)}")
    pr(f"  Q/Q33 = diag [{', '.join(f'{v:.10f}' for v in np.diag(Qn))}], max offdiag {np.abs(Qn - np.diag(np.diag(Qn))).max():.2e}")
    # sites, weights, common shift delta: power equality on each film centroid
    p = np.linalg.solve(B, g.T).T                 # Q p_i = g_i (lift scaled by 2; absorbed in w)
    Aw = []; bw = []
    for fi, (i, j, T, vs) in enumerate(films):
        x = np.array([pos(X, L, k, s) for k, s in vs]).mean(0)
        pj = p[j] + np.array(T, float) @ L
        row = np.zeros(n + 3)
        row[i] -= 1; row[j] += 1
        row[n:] = -2 * Q @ (pj - p[i])
        val = (x - p[i]) @ Q @ (x - p[i]) - (x - pj) @ Q @ (x - pj)
        Aw.append(row); bw.append(-val)
    row = np.zeros(n + 3); row[0] = 1; Aw.append(row); bw.append(0.0)
    Aw = np.array(Aw); bw = np.array(bw)
    ws, *_ = np.linalg.lstsq(Aw, bw, rcond=None)
    wres = np.abs(Aw @ ws - bw).max()
    w = ws[:n]; p = p + ws[n:]
    # full check: at each vertex the incident cells minimise Q-power over all n*125 sites
    shifts = np.array([(a, b, c) for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3)], float)
    sites = (p[:, None, :] + (shifts @ L)[None, :, :]).reshape(-1, 3)
    wt = np.repeat(w, len(shifts))
    labels = [(ci, tuple(int(v) for v in s)) for ci in range(n) for s in shifts]
    inc = {}
    for i, j, T, vs in films:
        for k, s in vs:   # translate the film instance so that vertex k sits at shift 0
            inc.setdefault((k, (0, 0, 0)), set()).update(
                {(i, tuple(-x for x in s)), (j, sub(T, s))})
    scale = np.sqrt(ev.max()) * np.abs(L).max()
    worst_tie = 0.0; min_gap = np.inf; bad = 0
    for k in range(len(X)):
        key = (k, (0, 0, 0))
        if key not in inc:
            continue
        cells = inc[key]
        x = X[k]
        dvec = sites - x
        pw = np.einsum("ij,jk,ik->i", dvec, Q, dvec) - wt
        mine = [pw[labels.index((ci, s))] for ci, s in cells]
        lo = min(pw)
        worst_tie = max(worst_tie, max(mine) - lo)
        others = np.array([pw[t] for t, lab in enumerate(labels) if lab not in cells])
        min_gap = min(min_gap, others.min() - max(mine))
        bad += len(cells) != 4
    pr(f"  weights: max residual {wres:.2e}; vertices checked with !=4 incident cells: {bad}")
    pr(f"  Q-power diagram check: max(incident - min) = {worst_tie / scale**2:.2e}, min gap to other sites = {min_gap / scale**2:.3e} (relative)")
    # incidence tangent nullity: unknowns X (3V), (n_f, d_f) (4F), L (9)
    V = len(X); nu = 3 * V + 4 * F + 9
    J = []
    for fi, (i, j, T, vs) in enumerate(films):
        nf = normals[fi]
        for k, s in vs:
            row = np.zeros(nu)
            row[3 * k: 3 * k + 3] = nf
            xs = pos(X, L, k, s)
            row[3 * V + 4 * fi: 3 * V + 4 * fi + 3] = xs
            row[3 * V + 4 * fi + 3] = -1
            for a in range(3):
                row[3 * V + 4 * F + 3 * a: 3 * V + 4 * F + 3 * a + 3] = s[a] * nf
            J.append(row)
        row = np.zeros(nu); row[3 * V + 4 * fi: 3 * V + 4 * fi + 3] = 2 * nf; J.append(row)
    J = np.array(J)
    s = np.linalg.svd(J, compute_uv=False)
    rank = int((s > 1e-9 * s[0]).sum())
    gap = (s[rank - 1] / s[0], s[rank] / s[0] if rank < len(s) else 0.0)
    pr(f"  incidence Jacobian {J.shape}: nullity {nu - rank} (4n+13 = {4 * n + 13}); kept/first-dropped singular value {gap[0]:.1e}/{gap[1]:.1e}")
    return Qn

if __name__ == "__main__":
    path = sys.argv[1]
    name, n, L, X, films = load(path)
    if len(sys.argv) > 2 and sys.argv[2] == "perturb":
        rng = np.random.default_rng(1)
        X = X.copy(); X[0] += 1e-5 * rng.standard_normal(3)
        name += " (vertex 0 moved by ~1e-5: negative control)"
        try:
            analyse(name, n, L, X, films, sys.stdout)
        except AssertionError as e:
            print("  stopped:", e)
    elif len(sys.argv) > 2 and sys.argv[2] == "shear":
        M = np.array([[1, 0, 0], [0, 1, 0], [0.15, 0, 1]])   # x -> x M (row vectors)
        Qn = analyse(name + " sheared by x->xM (positive control)", n, L @ M, X @ M, films, sys.stdout)
        Mi = np.linalg.inv(M)
        Qe = Mi @ Mi.T
        print(f"  expected Q = M^-1 M^-T (normalised): max |difference| = {np.abs(Qn - Qe / Qe[2, 2]).max():.2e}")
    else:
        analyse(name, n, L, X, films, sys.stdout)
