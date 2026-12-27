"""Numerical M-point (and X, R, Gamma) spectrum of the curved Weaire-Phelan foam,
with every eigenvector classified by the reflections sx, sy, sz (planes through
the origin) and R(x,y,z) = (y,x,z) + (1,1,1).

Uses the triangulated foam and the discrete second variation of wpmesh.py from
the record kelvin-double-bloch (GavinNull); nothing from kelvin-m-triplet.
Float64, numerical evidence only.

python msect.py m [m ...]   ->  msect_m<m>.json and a log on stdout
"""
import sys, json, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree
from wpmesh import Mesh, relax, S_of

SX = (np.diag([-1., 1, 1]), np.zeros(3))
SY = (np.diag([1., -1, 1]), np.zeros(3))
SZ = (np.diag([1., 1, -1]), np.zeros(3))
RR = (np.array([[0., 1, 0], [1, 0, 0], [0, 0, 1]]), np.ones(3))
# sx sy: the four traces above do not separate a doublet ++-/--- (or +++/--+) from the
# sum of two singlets with the same traces; tr(sx sy) is +2 for the doublets, -2 for such sums
SXY = (np.diag([-1., -1, 1]), np.zeros(3))


def vertex_map(mesh, X, op, phase):
    """image vertex and Bloch sign for each vertex; geometric symmetry defect."""
    A, b = op
    tree = cKDTree(np.mod(mesh.Pf, 2.0), boxsize=2.0)
    img = np.empty(mesh.nv, int)
    sg = np.empty(mesh.nv)
    defect = 0.0
    Z = mesh.Pf @ A.T + b
    dist, J = tree.query(np.mod(Z, 2.0))
    assert dist.max() < 1e-7, dist.max()
    for v, y in enumerate(mesh.Pf):
        z = Z[v]
        j = J[v]
        # lattice shift relative to the stored copy (stored coordinates may be 2 - eps)
        s = np.round((z - mesh.Pf[j]) / 2.0)
        assert np.abs(z - mesh.Pf[j] - 2 * s).max() < 1e-6
        img[v] = j
        sg[v] = (-1.0) ** (int(s @ np.array(phase)) % 2)
        # relaxed positions must map too (X = Pf-frame position + displacement)
        zx = A @ X[v] + b - 2 * s
        dx = zx - X[j]
        defect = max(defect, np.abs(dx - 2 * np.round(dx / 2)).max())
    assert len(set(img)) == mesh.nv
    return img, sg, defect


def act(U, img, sg, A):
    out = np.empty_like(U)
    out[img] = sg[:, None] * (U @ A.T)
    return out


def lowest(H, J, M, k, sigma=-5.0):
    n, r = H.shape[0], J.shape[0]
    K = sp.bmat([[H, sp.csr_matrix(J.T)], [sp.csr_matrix(J), None]]).tocsc()
    Bm = sp.diags(np.concatenate([M, np.zeros(r)])).tocsc()
    lu = spla.splu((K - sigma * Bm).tocsc())
    opi = spla.LinearOperator(K.shape, matvec=lu.solve)
    w, Xv = spla.eigsh(K, k=k, M=Bm, sigma=sigma, which='LM', OPinv=opi, tol=1e-11)
    o = np.argsort(w)
    return w[o], Xv[:n, o]


def clusters(w, rel=2e-5):
    out, cur = [], [0]
    for i in range(1, len(w)):
        if abs(w[i] - w[cur[-1]]) <= rel * abs(w[i]):
            cur.append(i)
        else:
            out.append(cur); cur = [i]
    out.append(cur)
    return out


def run(m, chain=()):
    """chain: coarser levels relaxed first; each re-references the next (as in bloch.py)."""
    t0 = time.time()
    prev = None
    for c in chain:
        cm = Mesh(c, coarse=prev)
        cq, _, _ = relax(cm, verbose=False)
        prev = (cm, cq)
    mesh = Mesh(m, coarse=prev)
    q, p, res = relax(mesh, verbose=False)
    A_, V = mesh.area_vol(q)
    X = mesh.X(q)
    va = np.bincount(mesh.tg.ravel(), np.repeat(
        0.5 * np.linalg.norm(np.cross(*(lambda C: (C[:, 1] - C[:, 0], C[:, 2] - C[:, 0]))(mesh.corners(X))), axis=1) / 3, 3),
        mesh.nv)
    out = dict(m=m, chain=list(chain), dofs=mesh.ndof, S=S_of(A_, mesh), kkt=res, sectors={})
    print(f'm={m} chain={list(chain)} dofs={mesh.ndof} S={out["S"]:.10f} KKT {res:.1e}  t={time.time()-t0:.0f}s', flush=True)
    jobs = [((1, 1, 0), 14, True), ((1, 0, 0), 8, False), ((1, 1, 1), 4, False), ((0, 0, 0), 6, False)]
    for ph, k, classify in jobs:
        d = mesh.derivs(q, p, phase=ph)
        J = d['J'] if ph != (0, 0, 0) else d['J'][:-1]
        Mv = mesh.mass(q)
        w, Q = lowest(d['H'], J, Mv, k)
        rec = dict(eig=[float(x) for x in w])
        line = f'  sector {ph}: ' + ' '.join(f'{x:.6f}' for x in w)
        if classify:
            maps = {}
            for name, op in (('sx', SX), ('sy', SY), ('sz', SZ), ('R', RR), ('sxy', SXY)):
                img, sg, defect = vertex_map(mesh, X, op, ph)
                maps[name] = (img, sg, op[0])
                rec['defect_' + name] = float(defect)
            Us = [(mesh.B @ Q[:, i]).reshape(-1, 3) for i in range(k)]
            W = va[:, None]
            cl = []
            for c in clusters(w):
                if c[-1] == k - 1:
                    break                       # cluster may be cut by k
                ch = {}
                for name, (img, sg, A) in maps.items():
                    D = np.array([[np.sum(W * Us[i] * act(Us[j], img, sg, A)) for j in c] for i in c])
                    ch[name] = float(np.trace(D))
                    ch[name + '_offnorm'] = float(np.linalg.norm(D @ D.T - np.eye(len(c))))
                lab = ''
                if len(c) == 1:
                    lab = ''.join('+' if ch[s] > 0 else '-' for s in ('sx', 'sy', 'sz')) + (' R=+1' if ch['R'] > 0 else ' R=-1')
                elif len(c) == 2 and ch['sxy'] > 1.5 and abs(ch['sx']) + abs(ch['sy']) + abs(ch['R']) < 0.5:
                    lab = '++-/---' if ch['sz'] < 0 else '+++/--+'
                cl.append(dict(values=[float(w[i]) for i in c], dim=len(c), label=lab,
                               **{kk: round(v, 6) for kk, v in ch.items()}))
            rec['clusters'] = cl
            line += '\n' + '\n'.join(
                f'     dim {x["dim"]}  {x["values"][0]:.6f}  tr sx {x["sx"]:+.4f} sy {x["sy"]:+.4f} sz {x["sz"]:+.4f} R {x["R"]:+.4f} sxsy {x["sxy"]:+.4f}  {x["label"]}'
                for x in cl)
            line += f'\n     symmetry defect of relaxed mesh: ' + ' '.join(f'{n} {rec["defect_"+n]:.1e}' for n in maps)
        out['sectors'][''.join(map(str, ph))] = rec
        print(line, flush=True)
    out['seconds'] = round(time.time() - t0, 1)
    print(f'  time {out["seconds"]}s', flush=True)
    tag = f'msect_m{m}' + ('_ref' + '-'.join(map(str, chain)) if chain else '')
    json.dump(out, open(tag + '.json', 'w'), indent=1)


if __name__ == '__main__':
    # arguments: m  or  m:c1,c2  (chained reference, e.g. 24:4,12)
    for a in sys.argv[1:]:
        m, _, ch = a.partition(':')
        run(int(m), tuple(int(c) for c in ch.split(',')) if ch else ())
