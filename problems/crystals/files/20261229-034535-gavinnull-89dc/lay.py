"""Floating-point model of 3-layer stackings of triangular lattices (in-plane spacing 1).

p = (f11, f12, h1, f21, f22, h2, f31, f32, h3): step k shifts the layer laterally by
f_k1 e1 + f_k2 e2 (e1 = (1,0), e2 = (1/2, sqrt3/2)) and raises it by h_k > 0.
Atoms: X0 = 0, X1 = step1, X2 = step1 + step2; period vector c = step1 + step2 + step3.
Returns per-atom sums A6, A12 (ordered pairs / 3) and E* = -A6^2 / (2 A12), the energy at the best scale.
"""
import numpy as np

S3 = np.sqrt(3.0)
AREA = S3 / 2
E1 = np.array([1.0, 0.0]); E2 = np.array([0.5, S3 / 2])

def tri_points(P):
    n = int(P / (S3 / 2)) + 3
    k = np.arange(-n, n + 1)
    a, b = np.meshgrid(k, k, indexing="ij")
    T = a.reshape(-1, 1) * E1 + b.reshape(-1, 1) * E2
    return T[np.einsum("ij,ij->i", T, T) <= (P + 2) ** 2]

TP = {}

def atoms(p):
    p = np.asarray(p, float)
    st = [(p[3 * k] * E1 + p[3 * k + 1] * E2, p[3 * k + 2]) for k in range(3)]
    S = [np.zeros(2), st[0][0], st[0][0] + st[1][0]]
    Z = [0.0, st[0][1], st[0][1] + st[1][1]]
    c = (st[0][0] + st[1][0] + st[2][0], st[0][1] + st[1][1] + st[2][1])
    return S, Z, c

def sums(p, P=12.0, Z0=3.0, M=60):
    if P not in TP:
        TP[P] = tri_points(P)
    T = TP[P]
    S, Z, (cl, cz) = atoms(p)
    a6 = a12 = 0.0
    for i in range(3):
        for j in range(3):
            for m in range(-M, M + 1):
                z = Z[j] - Z[i] + m * cz
                if abs(z) < Z0:
                    s = S[j] - S[i] + m * cl
                    # reduce s into the cell for a centred disc
                    s = s - np.round(s[1] / E2[1]) * E2
                    s = s - np.round(s[0]) * E1
                    r2 = np.einsum("ij,ij->i", T + s, T + s)
                    w = r2 <= P * P
                    q = r2[w] + z * z
                    q = q[q > 1e-12]
                    a6 += np.sum(q ** -3.0) + np.pi / (2 * AREA) * (P * P + z * z) ** -2
                    a12 += np.sum(q ** -6.0) + np.pi / (5 * AREA) * (P * P + z * z) ** -5
                else:
                    a6 += np.pi / (2 * AREA) * abs(z) ** -4.0
                    a12 += np.pi / (5 * AREA) * abs(z) ** -10.0
    return a6 / 3, a12 / 3

def estar(p, **kw):
    a6, a12 = sums(p, **kw)
    return -a6 * a6 / (2 * a12)

PLUS = (1 / 3, 1 / 3); MINUS = (2 / 3, 2 / 3)
H0 = np.sqrt(2 / 3)

def pattern(sig, h=H0):
    out = []
    for s in sig:
        out += list(PLUS if s == "+" else MINUS) + [h]
    return np.array(out)

if __name__ == "__main__":
    from scipy.optimize import minimize
    for sig in ("+++", "+-+", "++-"):
        p0 = pattern(sig)
        print(sig, "ideal", estar(p0))
        r = minimize(estar, p0, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-13, maxiter=20000))
        print(sig, "relaxed", r.fun, np.round(r.x, 7))
