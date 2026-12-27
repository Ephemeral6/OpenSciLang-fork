"""Tangent dimension of the stretched power-diagram family vs the full flat class (own implementation).
Family map: params (sites P[n,3] Cartesian, weights w[n], reference lattice Lr, stretch G incl. scale)
 -> each vertex = intersection of its 3 power bisectors (cells known from the rebuilt topology), then x -> x G;
 lattice L = Lr G. Jacobian by JAX autodiff."""
import sys, json, numpy as np
sys.path.insert(0, ".")
import flathess as fh
import jax, jax.numpy as jnp


def rank(A, rel=1e-8):
    s = np.linalg.svd(A, compute_uv=False)
    r = int((s > rel * s[0]).sum())
    return r, (float(s[r - 1]), float(s[r]) if r < len(s) else 0.0)


def null(A, rel=1e-8):
    U, s, Vt = np.linalg.svd(A)
    r = int((s > rel * s[0]).sum())
    return Vt[r:].T


for p in sys.argv[1:]:
    d, Lr, G, P, n, cells = fh.build(p)
    X, L, cf, uf, sp, nfo = fh.topology(d, Lr, G, P, n, cells)
    keys, sc = fh.topology.keys, fh.topology.sc
    foam = fh.Foam(X, L, cf, uf, n)
    x0 = foam.x0
    w = np.array(d["weights"], float)
    C = np.array([[m[0] for m in k] for k in keys]); T = np.array([[m[1] for m in k] for k in keys], float)

    def fam(q):
        Pq = q[:3 * n].reshape(n, 3); wq = q[3 * n:4 * n]
        Lq = q[4 * n:4 * n + 9].reshape(3, 3); Gq = q[4 * n + 9:].reshape(3, 3)
        Q = Pq[C] + T @ Lq                       # [nv,4,3] sites with images
        A = 2 * (Q[:, 1:] - Q[:, :1])
        b = jnp.sum(Q[:, 1:] ** 2, -1) - jnp.sum(Q[:, :1] ** 2, -1) - wq[C][:, 1:] + wq[C][:, :1]
        Xv = jnp.linalg.solve(A, b[..., None])[..., 0]
        return jnp.concatenate([(Xv @ Gq).ravel(), (Lq @ Gq).ravel()])

    q0 = np.r_[P.ravel(), w, Lr.ravel(), (G * sc).ravel()]
    xf = np.asarray(fam(q0))
    D = np.asarray(jax.jacfwd(fam)(q0))
    J = np.asarray(foam.Jc(x0)); npl = foam.nplan
    Jp, Jv = J[:npl], J[npl:]
    gdet = np.asarray(jax.grad(lambda x: jnp.linalg.det(x[-9:].reshape(3, 3)))(x0))
    # equal volume
    flat_eq = rank(J)[0]; flat_eq_dim = len(x0) - flat_eq - 6
    N = null(J @ D); r_eq, gap_eq = rank(D @ N)
    # no equal volume, det L fixed
    A2 = np.vstack([Jp, gdet]); flat_nv_dim = len(x0) - rank(A2)[0] - 6
    N2 = null(gdet[None] @ D); r_nv, gap_nv = rank(D @ N2)
    # frozen G (only Lr, sites, weights vary; G fixed) as negative control, no volume constraint
    Dg = D[:, :4 * n + 9]; N3 = null(gdet[None] @ Dg); r_fg, gap_fg = rank(Dg @ N3)
    # quotient by the rigid motions properly: dim(image + rigid) - 6 (not all rotations lie in the image if G is anisotropic)
    Rg = foam.rigid(x0); Bimg = Dg @ N3
    r_fg_q = rank(np.hstack([Bimg / np.linalg.norm(Bimg, axis=0).max(), Rg / np.linalg.norm(Rg, axis=0).max()]))[0] - 6
    r_nv_q = rank(np.hstack([D @ N2 / np.linalg.norm(D @ N2, axis=0).max(), Rg / np.linalg.norm(Rg, axis=0).max()]))[0] - 6
    out = dict(name=d["name"], n=n, reproduces=float(np.abs(xf - x0).max()),
               family_planarity=float(np.abs(Jp @ D).max()),
               flat_eqvol=flat_eq_dim, family_eqvol=r_eq - 6, gap_eq=gap_eq,
               flat_novol=flat_nv_dim, family_novol=r_nv - 6, gap_nv=gap_nv,
               family_fixG_novol=r_fg - 6, gap_fg=gap_fg, family_fixG_novol_quot=r_fg_q, family_novol_quot=r_nv_q, three_n_plus_7=3 * n + 7, four_n_plus_6=4 * n + 6)
    print(json.dumps(out), flush=True)
