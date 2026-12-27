"""Independent check of a flat periodic foam given as *_flat.json
(kelvin-flat-tcp attachment format: lattice rows, vertices_xyz, films with
the two cell ids, the periodic shift of the second cell, and a vertex ring of
(vertex id, lattice shift)).

Per cell: closed 2-manifold (every edge in exactly two of its films, Euler
characteristic 2, consistent orientation), volume by the divergence theorem,
convexity, planarity of films.  Globally: sum of volumes vs |det L|, Monte
Carlo coverage, S = A/V^(2/3) with A = 2F/n.  Finally a linear test of
whether the partition is a power (Laguerre) diagram, and per-cell area
signatures (equal signatures are necessary, not sufficient, for congruence).
Usage: python geomcheck.py file.json [more.json ...]
"""
import sys, json
from collections import defaultdict, Counter
import numpy as np


def load(fn):
    d = json.load(open(fn))
    L = np.array(d['lattice'], float)
    X = np.array(d['vertices_xyz'], float)
    films = []
    for f in d['films']:
        a, b = f['cells']
        t = np.array(f['shift'], int)
        ring = [(int(v), tuple(int(s) for s in sh)) for v, sh in f['verts']]
        films.append((a, b, t, ring))
    return d, L, X, films


def check(fn, rng):
    d, L, X, films = load(fn)
    n = int(d['cells'])
    det = abs(np.linalg.det(L))
    pos = lambda v, sh: X[v] + np.array(sh) @ L
    # film geometry
    F = 0.0
    planar = 0.0
    fdata = []
    for a, b, t, ring in films:
        P = np.array([pos(v, sh) for v, sh in ring])
        c = P.mean(0)
        u, s, vt = np.linalg.svd(P - c)
        nrm = vt[2]
        planar = max(planar, np.abs((P - c) @ nrm).max())
        av = 0.5 * sum(np.cross(P[k] - P[0], P[k + 1] - P[0]) for k in range(1, len(P) - 1))
        F += np.linalg.norm(av)
        fdata.append((P, av))
    # assemble cells: film as given belongs to cell a; to cell b shifted by -t
    sides = defaultdict(list)
    for k, (a, b, t, ring) in enumerate(films):
        sides[a].append((k, [(v, sh) for v, sh in ring], np.zeros(3, int)))
        sides[b].append((k, [(v, tuple(np.array(sh) - t)) for v, sh in ring], t))
    vols, ok_closed, ok_convex, convex_viol, nface = [], True, True, 0.0, []
    halfspaces = []
    sig = []
    for i in range(n):
        S = sides[i]
        nface.append(len(S))
        edges = Counter()
        verts = set()
        for k, ring, t in S:
            m = len(ring)
            for j in range(m):
                e = frozenset([ring[j], ring[(j + 1) % m]])
                edges[e] += 1
                verts.add(ring[j])
        if any(c != 2 for c in edges.values()):
            ok_closed = False
        chi = len(verts) - len(edges) + len(S)
        if chi != 2:
            ok_closed = False
        # orient films consistently by propagation
        orient = {0: 1}
        directed = {}
        stack = [0]
        rings = [r for _, r, _ in S]
        edge_to = defaultdict(list)
        for q, r in enumerate(rings):
            for j in range(len(r)):
                edge_to[frozenset([r[j], r[(j + 1) % len(r)]])].append(q)
        while stack:
            q = stack.pop()
            r = rings[q] if orient[q] > 0 else rings[q][::-1]
            for j in range(len(r)):
                e = frozenset([r[j], r[(j + 1) % len(r)]])
                for q2 in edge_to[e]:
                    if q2 == q:
                        continue
                    r2 = rings[q2]
                    m2 = len(r2)
                    # in q2 the edge must run r[j+1] -> r[j]
                    fwd = any(r2[x] == r[(j + 1) % len(r)] and r2[(x + 1) % m2] == r[j] for x in range(m2))
                    o2 = 1 if fwd else -1
                    if q2 in orient:
                        if orient[q2] != o2:
                            ok_closed = False
                    else:
                        orient[q2] = o2
                        stack.append(q2)
        if len(orient) != len(S):
            ok_closed = False
        Pc = [np.array([pos(v, sh) for v, sh in (rings[q] if orient[q] > 0 else rings[q][::-1])]) for q in range(len(S))]
        allv = np.array([pos(v, sh) for v, sh in verts])
        ctr = allv.mean(0)
        vol = 0.0
        avs = []
        for P in Pc:
            av = 0.5 * sum(np.cross(P[k] - P[0], P[k + 1] - P[0]) for k in range(1, len(P) - 1))
            vol += av @ (P[0] - ctr) / 3
            avs.append(av)
        sgn = 1 if vol > 0 else -1
        vol *= sgn
        vols.append(vol)
        hs = []
        for P, av in zip(Pc, avs):
            nn = sgn * av / np.linalg.norm(av)
            dd = nn @ P.mean(0)
            viol = (allv @ nn - dd).max()
            convex_viol = max(convex_viol, viol)
            hs.append((nn, dd))
        halfspaces.append((ctr, hs))
        sig.append((len(S), tuple(sorted(round(float(np.linalg.norm(av)), 9) for av in avs))))
    vols = np.array(vols)
    V = det / n
    Sval = 2 * F / n / V ** (2 / 3)
    # Monte Carlo coverage: count cells (with lattice images) containing each point
    Linv = np.linalg.inv(L)
    pts = rng.random((4000, 3)) @ L
    imgs = np.array([[a, b, c] for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3)]) @ L
    Y = pts[:, None, :] - imgs[None, :, :]
    hits = np.zeros(len(pts), int)
    for ctr, hs in halfspaces:
        N = np.array([h[0] for h in hs])
        D = np.array([h[1] for h in hs])
        inside = ((Y @ N.T - D) <= 1e-12).all(axis=2)
        hits += inside.sum(axis=1)
    cnt = Counter(hits.tolist())
    print('== %s' % fn.split('/')[-1])
    print('  cells %d, films %d, faces/cell %s' % (n, len(films), dict(sorted(Counter(nface).items()))))
    print('  S = %.15f   (2F/n / V^(2/3), F = %.12f, V = %.12f)' % (Sval, F, V))
    print('  volume spread (max-min)/V = %.2e, sum(vol)-|det| = %.2e' % ((vols.max() - vols.min()) / V, vols.sum() - det))
    print('  closed 2-manifolds, chi=2, orientable: %s; max convexity violation %.2e; max film non-planarity %.2e'
          % (ok_closed, convex_viol, planar))
    print('  Monte Carlo (4000 pts) cover-count histogram:', dict(cnt))
    groups = Counter(sig)
    print('  groups by face-area multiset signature (9 dp; not a congruence test):', sorted((k[0], v) for k, v in groups.items()))
    power_test(n, L, films, fdata, halfspaces)
    return Sval


def power_test(n, L, films, fdata, halfspaces):
    """Unknowns p_i (3n), c_i = |p_i|^2 - w_i (n); cell i maximises
    h_i(x) = 2 p_i.x - c_i.  The image of site b at q = p_b + T (T = t L, same
    weight) has h(x) = 2 q.x - c_b - 2 p_b.T - |T|^2.  A film between cell a
    (home) and that image needs h_a = h at each film vertex:
    2(p_b + T - p_a).x - c_b + c_a - 2 p_b.T - |T|^2 = 0  (linear)."""
    rows, rhs = [], []
    for (a, b, t, ring), (P, av) in zip(films, fdata):
        T = t @ L
        for x in P:
            r = np.zeros(4 * n)
            r[3 * b:3 * b + 3] += 2 * x - 2 * T
            r[3 * a:3 * a + 3] -= 2 * x
            r[3 * n + b] -= 1
            r[3 * n + a] += 1
            rows.append(r)
            rhs.append(-2 * T @ x + T @ T)
    A = np.array(rows)
    bvec = np.array(rhs)
    sol, res, rank, sv = np.linalg.lstsq(A, bvec, rcond=None)
    resid = np.abs(A @ sol - bvec).max()
    # sign test: (p_b + T - p_a) must point out of cell a through the film
    lam = []
    for (a, b, t, ring), (P, av) in zip(films, fdata):
        T = t @ L
        dvec = sol[3 * b:3 * b + 3] + T - sol[3 * a:3 * a + 3]
        ctr_a = halfspaces[a][0]
        out = av if av @ (P.mean(0) - ctr_a) > 0 else -av
        lam.append(dvec @ out / np.linalg.norm(out) / np.linalg.norm(dvec) if np.linalg.norm(dvec) > 0 else 0)
    print('  power-diagram test: rank %d of %d unknowns, max residual %.2e, min cos(site step, film normal) %.6f'
          % (rank, 4 * n, resid, min(lam)))
    # weaker necessary condition: sites p with (p_b + T - p_a) parallel to every film normal
    rows, rhs = [], []
    for (a, b, t, ring), (P, av) in zip(films, fdata):
        T = t @ L
        nn = av / np.linalg.norm(av)
        Cx = np.array([[0, -nn[2], nn[1]], [nn[2], 0, -nn[0]], [-nn[1], nn[0], 0]])  # Cx @ v = n x v
        for k in range(3):
            r = np.zeros(3 * n)
            r[3 * b:3 * b + 3] += Cx[k]
            r[3 * a:3 * a + 3] -= Cx[k]
            rows.append(r)
            rhs.append(-Cx[k] @ T)
    A = np.array(rows)
    bvec = np.array(rhs)
    sol, res, rank, sv = np.linalg.lstsq(A, bvec, rcond=None)
    print('  normals-only test (sites with site steps parallel to film normals): max residual %.2e (rank %d of %d)'
          % (np.abs(A @ sol - bvec).max(), rank, 3 * n))



if __name__ == '__main__':
    rng = np.random.default_rng(1)
    for fn in sys.argv[1:]:
        check(fn, rng)
