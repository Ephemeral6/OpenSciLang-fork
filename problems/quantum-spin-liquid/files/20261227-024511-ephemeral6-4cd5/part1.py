"""Part 1: bond counts, positive controls, quantum numbers, corner table, delta=0.02, open-boundary observables."""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
import model as m

np.set_printoptions(precision=12)
M, B = m.matrices()
print("== bond counts", {k: len(v) for k, v in B.items()}, "dim", m.DIM, "Zblock", len(m.REP))

# ---- positive control: 2x2 analytic spectrum
print("== 2x2 control")
def h2x2(g, dup=False):
    sx = np.array([[0, 1], [1, 0]]) / 2; sy = np.array([[0, -1j], [1j, 0]]) / 2; sz = np.diag([0.5, -0.5])
    def op(o, i):
        mats = [np.eye(2)] * 4; mats[i] = o
        r = mats[0]
        for q in mats[1:]:
            r = np.kron(r, q)
        return r
    def bb(i, j):
        return sum(op(o, i) @ op(o, j) for o in (sx, sy, sz))
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)] + ([(0, 1)] if dup else [])
    return sum(bb(*e) for e in edges) + g * (bb(0, 3) + bb(1, 2))
def analytic(g):
    ev = []
    for u in (0, 1):
        for v in (0, 1):
            for s in range(abs(u - v), u + v + 1):
                Q = u * (u + 1) + v * (v + 1)
                ev += [(s * (s + 1) + (g - 1) * Q - 3 * g) / 2] * (2 * s + 1)
    return np.sort(ev)
for g in (0, 0.5, 0.55, 1):
    e = np.linalg.eigvalsh(h2x2(g))
    print(f"g={g}: max|num-analytic|={np.max(abs(np.sort(e)-analytic(g))):.1e}")
vals, cnt = np.unique(np.round(np.linalg.eigvalsh(h2x2(0)), 10), return_counts=True)
print("g=0 levels", vals, "mult", cnt)
hd = h2x2(0, dup=True)
print("dup (0,1): E0=%.8f TrH2=%.3f TrH=%.3f (correct TrH2=%.3f)" % (np.linalg.eigvalsh(hd)[0], np.trace(hd @ hd).real, np.trace(hd).real, np.trace(h2x2(0) @ h2x2(0)).real))

# ---- positive control: Z-split spectrum vs unsplit
S2m = m.s2_matrix()
print("== Z-split vs unsplit Lanczos")
for (g, a, b) in [(0.5, 0, 0), (0.55, 0.1, 0.1)]:
    Hf = m.ham4(M, g, a, g * b) / 4
    wf = np.sort(eigsh(Hf, k=10, which="SA", tol=0, v0=np.ones(m.DIM) + np.arange(m.DIM) * 1e-4, ncv=60)[0])
    wp, _ = m.low(M, g, a, b, +1, k=8); wm, _ = m.low(M, g, a, b, -1, k=8)
    ws = np.sort(np.concatenate([wp, wm]))[:10]
    print((g, a, b), "max diff lowest 8:", "%.1e" % np.max(abs(ws[:8] - wf[:8])))


def F(g, a, b, M=M, c=None, full=False):
    wp, vp = m.low(M, g, a, b, +1, k=3, c=c)
    wm, vm = m.low(M, g, a, b, -1, k=2, c=c)
    if full:
        return wp, vp, wm, vm
    return wp[1] - wm[0]


print("== quantum numbers of lowest states (s2, <Rx>, <Rd>, <Z>)")
for (g, a, b) in [(0.5, 0, 0), (0.55, 0, 0), (0.525, 0.05, 0.05), (0.5, 0.1, 0), (0.55, 0, 0.1)]:
    wp, vp, wm, vm = F(g, a, b, full=True)
    print((g, a, b))
    for lab, w, v in [("Z+0", wp[0], vp[:, 0]), ("Z+1", wp[1], vp[:, 1]), ("Z+2", wp[2], vp[:, 2]), ("Z-0", wm[0], vm[:, 0]), ("Z-1", wm[1], vm[:, 1])]:
        print("   %s E=%.9f  qn=%s" % (lab, w, np.round(m.quantum_numbers(v, S2m), 9)))

print("== corner table F(g) and delta=0.02")
for (a, b) in [(0, 0), (0.1, 0), (0, 0.1), (0.1, 0.1)]:
    print((a, b), "F(0.50)=%+.12f F(0.55)=%+.12f" % (F(0.5, a, b), F(0.55, a, b)))
print("delta=0.02: F(0.50,0,0.02)=%+.12f F(0.55,0.02,0)=%+.12f" % (F(0.5, 0, 0.02), F(0.55, 0.02, 0)))
print("F(0.50,0,0.033)=%+.6e F(0.55,0.033,0)=%+.6e F(0.50,0,0.0331)=%+.6e" % (F(0.5, 0, 0.033), F(0.55, 0.033, 0), F(0.5, 0, 0.0331)))

print("== open-boundary observables")
def bondop(i, j):
    return m.bond_matrix([(i, j)]).astype(float) / 4
for g in (0.5, 0.55):
    wp, vp, wm, vm = F(g, 0, 0, full=True)
    v = vp[:, 0] / np.linalg.norm(vp[:, 0])
    E0 = wp[0]
    # staggered moment: (sum eps_i S_i)^2 = 3N/4 + 2 sum_{i<j} eps_i eps_j S_i.S_j
    eps = [(-1) ** (i % 4 + i // 4) for i in range(16)]
    pos = [(i, j) for i in range(16) for j in range(i + 1, 16) if eps[i] * eps[j] > 0]
    neg = [(i, j) for i in range(16) for j in range(i + 1, 16) if eps[i] * eps[j] < 0]
    Ms = (12 * sp.identity(m.DIM) + (m.bond_matrix(pos).astype(float) - m.bond_matrix(neg).astype(float)) / 2)
    Ms2 = v @ (Ms @ v) / 256
    hb = [(x + 4 * y, x + 1 + 4 * y) for y in range(4) for x in range(3)]
    vb = [(x + 4 * y, x + 4 * (y + 1)) for y in range(3) for x in range(4)]
    Dx = sum(((-1) ** (i % 4)) * bondop(i, j) for i, j in hb) / 12
    Dy = sum(((-1) ** (i // 4)) * bondop(i, j) for i, j in vb) / 12
    dx = v @ (Dx @ v); dy = v @ (Dy @ v)
    dx2 = (Dx @ v) @ (Dx @ v); dy2 = (Dy @ v) @ (Dy @ v)
    out = {"E0/16": E0 / 16, "S(pi,pi)": 16 * Ms2, "Ms2": Ms2, "Dx": dx, "Dy": dy, "Dx2": dx2, "Dy2": dy2,
           "varx": dx2 - dx ** 2, "vary": dy2 - dy ** 2}
    for name, (p, q) in [("h", ((4, 5), (6, 7))), ("v", ((1, 5), (9, 13)))]:
        Bp, Bq = bondop(*p), bondop(*q)
        b1 = v @ (Bp @ v); b2 = v @ (Bq @ v); bb = (Bp @ v) @ (Bq @ v)
        out[name + " <B>"] = b1; out[name + " <B'>"] = b2; out[name + " <BB'>"] = bb; out[name + " conn"] = bb - b1 * b2
    out["Es-E0"] = wp[1] - E0; out["Et-E0"] = wm[0] - E0
    print("g=%.2f" % g)
    for k, val in out.items():
        print("   %-10s %.9f" % (k, val))
