"""Low spectra with S, momentum and point-group labels; ground-state observables.
Torus at g=0, 0.50, 0.55; open 4x4 at g=0.50, 0.55."""
import sys
import numpy as np
import ed

TOL = 1e-9  # degeneracy clustering tolerance (negative control: 1e-3)
if len(sys.argv) > 1:
    TOL = float(sys.argv[1])
KEIG = 90

st, idx = ed.basis(8)
S2 = ed.S2_matrix(st, idx)
Tx = ed.perm_matrix(st, idx, ed.p_tx())
Ty = ed.perm_matrix(st, idx, ed.p_ty())
ops = {
    True: (ed.perm_matrix(st, idx, ed.p_rot(0, 0)), ed.perm_matrix(st, idx, ed.p_mirx(0)),
           ed.perm_matrix(st, idx, ed.p_diag())),
    False: (ed.perm_matrix(st, idx, ed.p_rot(1.5, 1.5)), ed.perm_matrix(st, idx, ed.p_mirx(1.5)),
            ed.perm_matrix(st, idx, ed.p_diag())),
}
pair = {p: ed.bond_matrix(st, idx, [p]) for p in ed.allpairs()}


def proj(V, M):
    return V.conj().T @ (M @ V)


def joint(V, mats):
    """Joint eigenbasis of commuting normal operators restricted to span(V)."""
    rng = np.random.default_rng(1)
    c = rng.normal(size=len(mats)) + 0.3
    A = sum(ci * proj(V, M) for ci, M in zip(c, mats))
    _, U = np.linalg.eig(A)
    # orthonormalise (eigenvalues are distinct generically)
    U, _ = np.linalg.qr(U)
    W = V @ U
    vals = [[np.vdot(W[:, n], M @ W[:, n]) for M in mats] for n in range(W.shape[1])]
    return W, vals


def kname(t):
    a = np.angle(t)
    return int(round(a / (np.pi / 2))) % 4  # units of pi/2


def characters(W, periodic):
    R, Mx, Dg = ops[periodic]
    chi_R = np.real(np.trace(proj(W, R)))
    chi_R2 = np.real(np.trace(proj(W, R @ R)))
    chi_m = np.real(np.trace(proj(W, Mx)))
    chi_d = np.real(np.trace(proj(W, Dg)))
    n = W.shape[1]
    # C4v character table: classes E, 2C4, C2, 2sigma_v(axis), 2sigma_d(diag)
    tab = {"A1": (1, 1, 1, 1, 1), "A2": (1, 1, 1, -1, -1), "B1": (1, -1, 1, 1, -1),
           "B2": (1, -1, 1, -1, 1), "E": (2, 0, -2, 0, 0)}
    chi = (n, chi_R, chi_R2, chi_m, chi_d)
    w = (1, 2, 1, 2, 2)
    dec = {}
    for k, t in tab.items():
        m = sum(wi * ci * ti for wi, ci, ti in zip(w, chi, t)) / 8
        if abs(m) > 1e-6:
            dec[k] = round(m, 6)
    return dec


def labels(V, periodic):
    """Return list of (S, momentum or None, irreps-dict) for a degenerate cluster."""
    s2 = proj(V, S2)
    ev, U = np.linalg.eigh(np.real(s2))
    Sv = (-1 + np.sqrt(1 + 4 * np.clip(ev, 0, None))) / 2
    out = []
    for Sval in sorted(set(np.round(Sv).astype(int))):
        sel = np.abs(Sv - Sval) < 1e-6
        W = V @ U[:, sel]
        if periodic:
            Wk, vals = joint(W.astype(complex), [Tx, Ty])
            moms = {}
            for n, (a, b) in enumerate(vals):
                moms.setdefault((kname(a), kname(b)), []).append(n)
            for k, cols in sorted(moms.items()):
                dec = characters(Wk[:, cols], True) if k in ((0, 0), (2, 2)) else {}
                out.append((Sval, k, len(cols), dec))
        else:
            out.append((Sval, None, W.shape[1], characters(W, False)))
    return out


def kstr(k):
    m = {0: "0", 1: "pi/2", 2: "pi", 3: "-pi/2"}
    return "(" + m[k[0]] + "," + m[k[1]] + ")"


def corr(v):
    C = np.full((16, 16), 0.75)
    for (i, j), M in pair.items():
        C[i, j] = C[j, i] = v @ (M @ v)
    return C


def SQ(C, qx, qy):
    r = np.array([[i % 4, i // 4] for i in range(16)])
    ph = np.exp(1j * (qx * r[:, 0] + qy * r[:, 1]))
    return float(np.real(np.conj(ph) @ C @ ph)) / 16


def conn(v, b, d):
    Bb = pair[tuple(sorted(b))] @ v
    Bd = pair[tuple(sorted(d))] @ v
    return Bb @ Bd - (v @ Bb) * (v @ Bd)


def stag(v, nn, horizontal):
    bl = [b for b in nn if (abs(b[0] - b[1]) in (1, 3)) == horizontal]
    sgn = []
    for (i, j) in bl:
        if horizontal:
            # starting site: the one whose +x neighbour is the other
            a = i if (i % 4 + 1) % 4 == j % 4 else j
            sgn.append((-1) ** (a % 4))
        else:
            a = i if (i // 4 + 1) % 4 == j // 4 else j
            sgn.append((-1) ** (a // 4))
    D = sum(s * pair[b] for s, b in zip(sgn, bl)) / len(bl)
    Dv = D @ v
    m = v @ Dv
    return len(bl), m, Dv @ Dv - m * m


def run(periodic, g, H1, H2, nn):
    H = H1 + g * H2
    w, v = ed.lowest(H, KEIG)
    groups = ed.cluster(w, TOL)
    groups = [gr for gr in groups if w[gr[-1]] < w[-1] - 1e-6]
    name = "torus" if periodic else "open"
    print(f"\n## {name} g={g}: {len(w)} Sz=0 eigenpairs, max residual "
          f"{max(np.linalg.norm(H @ v[:, n] - w[n] * v[:, n]) for n in range(len(w))):.1e}")
    levels = []
    for n, gr in enumerate(groups[:12]):
        lab = labels(v[:, gr], periodic)
        levels.append((w[gr[0]], lab, len(gr)))
        desc = "; ".join(
            f"S={S} " + (kstr(k) + " " if k is not None else "") + f"dimSz0={d}" + (" " + str(dec) if dec else "")
            for S, k, d, dec in lab)
        print(f"{n+1:2d} E={w[gr[0]]:.10f} spread={w[gr[-1]]-w[gr[0]]:.1e} | {desc}")
    E0 = w[0]
    v0 = v[:, 0]
    trip = [E for E, lab, _ in levels if any(S == 1 for S, *_ in lab)]
    sing = [E for E, lab, _ in levels[1:] if any(S == 0 for S, *_ in lab)]
    Et, Es = trip[0], sing[0]
    nbelow = sum(d for E, lab, _ in levels[1:] for S, k, d, dec in lab if S == 0 and E < Et)
    print(f"E0={E0:.12f} E0/16={E0/16:.12f} Delta_s={Es-E0:.12f} Delta_t={Et-E0:.12f} "
          f"singlet states (with spatial degeneracy) below first triplet: {nbelow}")
    C = corr(v0)
    print(f"S(pi,pi)={SQ(C,np.pi,np.pi):.12f} S(pi,0)={SQ(C,np.pi,0):.12f} S(0,pi)={SQ(C,0,np.pi):.12f}")
    print("C_0j:", " ".join(f"{j}:{C[0,j]:.10f}" for j in range(16)))
    for hz in (True, False):
        nb, m, var = stag(v0, nn, hz)
        print(f"D_{'x' if hz else 'y'}: bonds={nb} <D>={m:.12f} Var={var:.12f}")
    for b, d in [((5, 6), (1, 2)), ((5, 6), (9, 10)), ((5, 6), (13, 14)), ((4, 5), (6, 7)), ((5, 6), (0, 4)),
                 ((5, 9), (4, 8)), ((5, 9), (6, 10)), ((5, 9), (7, 11)), ((1, 5), (9, 13)), ((5, 9), (0, 1))]:
        print(f"D({b},{d})={conn(v0,b,d):.10f}")
    return E0, v0, levels


if __name__ == "__main__":
    nnP, ddP = ed.bonds(True)
    nnO, ddO = ed.bonds(False)
    H1P, H2P = ed.bond_matrix(st, idx, nnP), ed.bond_matrix(st, idx, ddP)
    H1O, H2O = ed.bond_matrix(st, idx, nnO), ed.bond_matrix(st, idx, ddO)
    print("clustering tolerance", TOL)
    for g in (0.0, 0.50, 0.55):
        EP, vP, _ = run(True, g, H1P, H2P, nnP)
        if g > 0:
            EO, vO, _ = run(False, g, H1O, H2O, nnO)
            W = (H1P - H1O) + g * (H2P - H2O)
            HO = H1O + g * H2O
            a = vP @ (W @ vP)
            b = vP @ (HO @ vP) - EO
            print(f"E_P-E_O={EP-EO:.13f} = <W>_P {a:.13f} + (<H_O>_P - E_O) {b:.13f}")
