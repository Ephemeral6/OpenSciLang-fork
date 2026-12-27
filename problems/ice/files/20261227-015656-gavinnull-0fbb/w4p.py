"""Independent rigid TIP4P-family evaluator, relaxer and CHILL+ classifier (numpy/scipy).
Written for the verification of ice-150-search; does not import the topic's water.py.
Parameters from the primary papers:
  TIP4P      Jorgensen et al. 1983, Table I: A = 600e3 kcal A^12/mol, C = 610 kcal A^6/mol, qH = 0.52, rOM = 0.15
  TIP4P/2005 Abascal & Vega 2005, Table I: eps/k = 93.2 K, sigma = 3.1589, qH = 0.5564, dOM = 0.1546
  TIP4P/Ice  Abascal et al. 2005, parameter table: eps/k = 106.1 K, sigma = 3.1668, qH = 0.5897, dOM = 0.1577
Rigid geometry rOH = 0.9572 A, HOH = 104.52 deg. Coulomb constant 1389.3526 kJ A/mol/e^2 (topic convention).
Isolated cluster, all pairs, no cutoff. Energies in kJ/mol.
"""
import numpy as np
from scipy.optimize import minimize
try:
    from scipy.special import sph_harm_y

    def Y3(m, az, pol):
        return sph_harm_y(3, m, pol, az)
except ImportError:  # older scipy
    from scipy.special import sph_harm

    def Y3(m, az, pol):
        return sph_harm(m, 3, az, pol)

KCAL = 4.184
RGAS = 0.008314462618  # kJ/mol/K (CODATA; public_pool.py and hop_search.py outputs were made with 0.0083144626, see README)
COUL = 1389.3526
ROH, THETA = 0.9572, np.deg2rad(104.52)


def lj_from_sigma(epsK, sigma):
    e = epsK * RGAS
    return 4 * e * sigma ** 12, 4 * e * sigma ** 6


MODELS = {
    'tip4p': dict(q=0.52, d=0.15, A=600e3 * KCAL, C=610.0 * KCAL),
    'tip4p-2005': dict(q=0.5564, d=0.1546, **dict(zip('AC', lj_from_sigma(93.2, 3.1589)))),
    'tip4p-ice': dict(q=0.5897, d=0.1577, **dict(zip('AC', lj_from_sigma(106.1, 3.1668)))),
}


def read_xyz(path):
    """All frames of an XYZ file: list of (comment, array (n,3,3) O,H,H)."""
    lines = open(path, encoding='utf-8').read().splitlines()
    out, k = [], 0
    while k < len(lines):
        if not lines[k].strip():
            k += 1
            continue
        n = int(lines[k])
        rows = [l.split() for l in lines[k + 2:k + 2 + n]]
        names = [r[0] for r in rows]
        assert names == ['O', 'H', 'H'] * (n // 3), path
        xyz = np.array([[float(v) for v in r[1:4]] for r in rows]).reshape(-1, 3, 3)
        out.append((lines[k + 1], xyz))
        k += 2 + n
    return out


def model_of(comment, default='tip4p'):
    for w in comment.split():
        if w.startswith('model='):
            return w[6:]
    return default


# ---------- rigid body representation ----------
# body frame: O at origin, H at (+-s, 0, c) with c = ROH cos(theta/2), s = ROH sin(theta/2)
_c, _s = ROH * np.cos(THETA / 2), ROH * np.sin(THETA / 2)
BODY_H = np.array([[_s, 0.0, _c], [-_s, 0.0, _c]])


def frames_from_atoms(x):
    """Orientation matrices R (columns = body axes in lab) from O,H,H; exact model shape by projection.
    Body z = H-O-H bisector, body x = H1-H2 direction orthogonalised, body y = z cross x."""
    o, h1, h2 = x[:, 0], x[:, 1], x[:, 2]
    u = (h1 - o) / np.linalg.norm(h1 - o, axis=1)[:, None]
    v = (h2 - o) / np.linalg.norm(h2 - o, axis=1)[:, None]
    z = u + v
    z /= np.linalg.norm(z, axis=1)[:, None]
    xx = u - v
    xx -= (xx * z).sum(1)[:, None] * z
    xx /= np.linalg.norm(xx, axis=1)[:, None]
    y = np.cross(z, xx)
    R = np.stack([xx, y, z], axis=2)
    return o.copy(), R


def atoms_from_frames(o, R):
    h = np.einsum('nij,kj->nki', R, BODY_H) + o[:, None, :]
    return np.concatenate([o[:, None, :], h], axis=1)


def sites(o, R, d):
    """Charge sites H1, H2, M (n,3,3)."""
    h = np.einsum('nij,kj->nki', R, BODY_H) + o[:, None, :]
    m = o + d * R[:, :, 2]
    return np.concatenate([h, m[:, None, :]], axis=1)


def energy_forces(o, R, model):
    """Total energy, forces on O (LJ) and on charge sites (n,3,3)."""
    p = MODELS[model]
    q = np.array([p['q'], p['q'], -2 * p['q']])
    s = sites(o, R, p['d'])
    n = len(o)
    iu, ju = np.triu_indices(n, 1)
    dO = o[iu] - o[ju]
    r2 = (dO * dO).sum(1)
    ir6 = 1 / r2 ** 3
    e = (p['A'] * ir6 * ir6 - p['C'] * ir6).sum()
    g = (12 * p['A'] * ir6 * ir6 - 6 * p['C'] * ir6) / r2
    fO = np.zeros((n, 3))
    np.add.at(fO, iu, g[:, None] * dO)
    np.add.at(fO, ju, -g[:, None] * dO)
    fS = np.zeros((n, 3, 3))
    for a in range(3):
        for b in range(3):
            d = s[iu, a] - s[ju, b]
            rr = np.sqrt((d * d).sum(1))
            ee = COUL * q[a] * q[b] / rr
            e += ee.sum()
            f = (ee / (rr * rr))[:, None] * d
            np.add.at(fS[:, a], iu, f)
            np.add.at(fS[:, b], ju, -f)
    return e, fO, fS, s


def energy(o, R, model):
    return energy_forces(o, R, model)[0]


def hat(w):
    W = np.zeros(w.shape[:-1] + (3, 3))
    W[..., 0, 1], W[..., 0, 2] = -w[..., 2], w[..., 1]
    W[..., 1, 0], W[..., 1, 2] = w[..., 2], -w[..., 0]
    W[..., 2, 0], W[..., 2, 1] = -w[..., 1], w[..., 0]
    return W


def expm_so3(w):
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    W = hat(w)
    small = th < 1e-8
    ths = np.where(small, 1.0, th)
    A = np.where(small, 1.0, np.sin(ths) / ths)
    B = np.where(small, 0.5, (1 - np.cos(ths)) / ths ** 2)
    return np.eye(3) + A * W + B * (W @ W)


def left_jacobian(w):
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    W = hat(w)
    small = th < 1e-6
    ths = np.where(small, 1.0, th)
    B = np.where(small, 0.5, (1 - np.cos(ths)) / ths ** 2)
    Cc = np.where(small, 1.0 / 6, (ths - np.sin(ths)) / ths ** 3)
    return np.eye(3) + B * W + Cc * (W @ W)


class Rigid:
    """Generalised coordinates: O positions and rotation vectors w with R = exp(hat w) R0."""

    def __init__(self, o0, R0, model):
        self.o0, self.R0, self.model = o0, R0, model
        self.n = len(o0)

    def unpack(self, x):
        x = x.reshape(self.n, 6)
        return self.o0 + x[:, :3], expm_so3(x[:, 3:]) @ self.R0, x[:, 3:]

    def fg(self, x):
        o, R, w = self.unpack(x)
        e, fO, fS, s = energy_forces(o, R, self.model)
        ftot = fO + fS.sum(1)
        torque = np.cross(s - o[:, None, :], fS).sum(1)
        gw = -np.einsum('nji,nj->ni', left_jacobian(w), torque)
        g = np.concatenate([-ftot, gw], axis=1)
        return e, g.ravel()


def tangent_gradient(o, R, model):
    """Gradient w.r.t. O translation and infinitesimal rotation about O (the topic's convention)."""
    return Rigid(o, R, model).fg(np.zeros(6 * len(o)))


def relax(o, R, model, gtol=1e-7, rounds=6):
    for _ in range(rounds):
        sys_ = Rigid(o, R, model)
        res = minimize(sys_.fg, np.zeros(6 * len(o)), jac=True, method='L-BFGS-B',
                       options=dict(maxiter=20000, maxcor=30, ftol=1e-16, gtol=gtol))
        o, R, _ = sys_.unpack(res.x)
        e, g = tangent_gradient(o, R, model)
        if np.abs(g).max() < gtol * 10:
            break
    return o, R, e, np.abs(g).max()


# ---------- CHILL+ via complex q3m vectors ----------

def _q3(vecs):
    """Sum over given unit vectors of Y_3m, m=-3..3."""
    if len(vecs) == 0:
        return np.zeros(7, complex)
    v = np.asarray(vecs)
    pol = np.arccos(np.clip(v[:, 2], -1, 1))
    az = np.arctan2(v[:, 1], v[:, 0])
    return np.array([Y3(m, az, pol).sum() for m in range(-3, 4)])


def chill(o, cutoff=3.5, strict=False, min_core=10):
    """Return kinds ('Ih','Ic',''), largest connected ice group, and decision margins.
    default: neighbours = up to 4 nearest O strictly closer than cutoff; edges if either lists the other.
    strict: neighbours = all O closer than cutoff; only molecules with exactly 4 are typed; edges = neighbour pairs."""
    n = len(o)
    D = np.linalg.norm(o[:, None] - o[None], axis=2)
    np.fill_diagonal(D, np.inf)
    near = []
    dist_margin = np.inf
    for i in range(n):
        order = np.argsort(D[i])
        inside = [j for j in order if D[i, j] < cutoff]
        near.append(inside if strict else inside[:4])
        # distance decisions that matter: any distance close to cutoff among the 5 nearest
        for j in order[:6]:
            dist_margin = min(dist_margin, abs(D[i, j] - cutoff))
    q = []
    for i in range(n):
        vecs = [(o[j] - o[i]) / D[i, j] for j in near[i]]
        q.append(_q3(vecs))
    q = np.array(q)
    norm = np.sqrt((np.abs(q) ** 2).sum(1))
    kinds, cmargin = [], np.inf
    for i in range(n):
        if len(near[i]) != 4:
            kinds.append('')
            continue
        cs = []
        for j in near[i]:
            c = (q[i] * np.conj(q[j])).sum().real / (norm[i] * norm[j])
            cs.append(c)
            cmargin = min(cmargin, abs(c + 0.8), abs(c + 0.35), abs(c - 0.25))
        st = sum(c <= -0.8 for c in cs)
        ec = sum(-0.35 <= c <= 0.25 for c in cs)
        kinds.append('Ic' if st == 4 else 'Ih' if (st, ec) == (3, 1) else '')
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in near[i]:
            adj[i].add(j)
            adj[j].add(i)
    seen, best = set(), []
    for i in range(n):
        if kinds[i] and i not in seen:
            grp, todo = [], [i]
            seen.add(i)
            while todo:
                a = todo.pop()
                grp.append(a)
                for b in adj[a]:
                    if kinds[b] and b not in seen:
                        seen.add(b)
                        todo.append(b)
            if len(grp) > len(best):
                best = sorted(grp)
    return kinds, best, dist_margin, cmargin


def hbonds(o, R):
    x = atoms_from_frames(o, R)
    cnt = 0
    for i in range(len(o)):
        for h in (1, 2):
            oh = x[i, 0] - x[i, h]
            for j in range(len(o)):
                if j == i:
                    continue
                if np.linalg.norm(x[i, 0] - x[j, 0]) < 3.5:
                    hj = x[j, 0] - x[i, h]
                    if oh @ hj / np.linalg.norm(oh) / np.linalg.norm(hj) < -np.cos(np.deg2rad(30)):
                        cnt += 1
    return cnt
