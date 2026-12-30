"""Float scan (numerical only): constants of the Damboeck three-step stacking argument
(as in record 4eb3) on a grid of (a, h), then the margins for candidate windows
[al,ah] x [hl,hh]:  ch = (gamma1 - S_B)/2,  cu = kappa - S_H/2,  cD = Dmin - Dtail.
Usage: python3 scan.py
"""
import numpy as np
from scipy.special import kv, gamma

SQ3 = np.sqrt(3.0)


def rec(a, rmax=10):
    K0 = 4 * np.pi / (SQ3 * a)
    b1 = K0 * np.array([SQ3 / 2, -0.5]); b2 = K0 * np.array([0.0, 1.0])
    return np.array([m * b1 + n * b2 for m in range(-rmax, rmax + 1) for n in range(-rmax, rmax + 1)
                     if (m, n) != (0, 0)])


def F(s, K, z):
    return 2 * np.pi / gamma(s) * (K / (2 * z)) ** (s - 1) * kv(s - 1, K * z)


def parts(a, z, ks):
    A = SQ3 * a * a / 2; K = np.linalg.norm(ks, axis=1)
    c = (F(6, K, z) - 2 * F(3, K, z)) / A
    # d^2/dz^2 of F_t: 4 t(t+1) z^2 F_{t+2} - 2 t F_{t+1}
    c2 = ((4 * 6 * 7 * z * z * F(8, K, z) - 12 * F(7, K, z))
          - 2 * (4 * 3 * 4 * z * z * F(5, K, z) - 6 * F(4, K, z))) / A
    M2 = (np.pi / A) * (22 * z ** -12 - 20 * z ** -6)
    return K, c, c2, M2


AS = np.round(np.arange(0.92, 1.0401, 0.005), 4)
HS = np.round(np.arange(0.66, 1.0001, 0.005), 4)
TH = np.linspace(0, np.pi / 3, 25)
RR = np.linspace(0.01, 1, 100)

g1 = np.zeros((len(AS), len(HS)))
kap = np.zeros_like(g1)
D2 = np.zeros((len(AS), len(HS)))       # D(z) at z = 2h
for ia, a in enumerate(AS):
    ks = rec(a); w = a * np.array([1.5, SQ3 / 2]) / 3
    cw = np.cos(ks @ w)
    M = np.array([[a, a / 2], [0, a * SQ3 / 2]])
    pts = []
    for th in TH:
        d = np.array([np.cos(th), np.sin(th)])
        for rr in RR:
            u = rr * a / SQ3 * d; p = w + u
            lam = np.linalg.solve(M, p)
            if lam.min() < -1e-12 or lam.sum() > 1 + 1e-12:
                continue
            pts.append((p, u @ u))
    P = np.array([p for p, _ in pts]); UU = np.array([q for _, q in pts])
    cosP = np.cos(P @ ks.T)  # (npts, nk)
    for ih, h in enumerate(HS):
        K, c, c2, M2 = parts(a, h, ks)
        g1[ia, ih] = M2 + np.sum(c2 * cw)
        kap[ia, ih] = np.min((cosP @ c - np.sum(c * cw)) / UU)
        K, c, c2, M2 = parts(a, 2 * h, ks)
        D2[ia, ih] = np.sum(c * (cw - 1))


def far(a, z):
    ks = rec(a, 6); w = a * np.array([1.5, SQ3 / 2]) / 3; cw = np.cos(ks @ w)
    K, c, c2, M2 = parts(a, z, ks)
    B = max(-(M2 + np.sum(c2)), -(M2 + np.sum(c2 * cw)))
    H = 0.5 * np.sum(K * K * np.abs(c))
    D = abs(np.sum(c * (cw - 1)))
    return B, H, D


def window(al, ah, hl, hh):
    ia = (AS >= al - 1e-9) & (AS <= ah + 1e-9)
    ih = (HS >= hl - 1e-9) & (HS <= hh + 1e-9)
    G1 = g1[np.ix_(ia, ih)].min(); KA = kap[np.ix_(ia, ih)].min(); DM = D2[np.ix_(ia, ih)].min()
    SB = SH = DT = 0.0
    for j in range(2, 25):
        Bj = Hj = Dj = 0.0
        for a in (al, ah):
            for z in np.linspace(hl * j, hh * j, 5):
                B, H, D = far(a, z)
                Bj, Hj, Dj = max(Bj, B), max(Hj, H), max(Dj, D)
        SB += j * j * Bj; SH += j * j * Hj
        if j >= 3:
            DT += (j - 1) * Dj
    return G1, SB, KA, SH, DM, DT


print('grid a', AS[0], AS[-1], 'h', HS[0], HS[-1])
print('h   ' + ' '.join('%7.3f' % a for a in AS[::2]))
for ih, h in enumerate(HS[::2]):
    print('%.3f g1 ' % h + ' '.join('%7.1f' % g1[ia, 2 * ih] for ia in range(0, len(AS), 2)))
for ih, h in enumerate(HS[::2]):
    print('%.3f kap ' % h + ' '.join('%7.3f' % kap[ia, 2 * ih] for ia in range(0, len(AS), 2)))
for ih, h in enumerate(HS[::2]):
    print('%.3f D2h ' % h + ' '.join('%8.2e' % D2[ia, 2 * ih] for ia in range(0, len(AS), 2)))

cands = []
for al, ah in [(0.96, 0.99), (0.95, 0.99), (0.95, 1.0), (0.94, 1.0), (0.93, 1.01), (0.92, 1.02), (0.94, 0.99), (0.96, 1.0)]:
    for hl in np.round(np.arange(0.68, 0.7601, 0.01), 3):
        for hh in np.round(np.arange(0.83, 0.9601, 0.01), 3):
            G1, SB, KA, SH, DM, DT = window(al, ah, hl, hh)
            ch, cu, cD = (G1 - SB) / 2, KA - SH / 2, DM - DT
            ok = ch > 0 and cu > 0 and cD > 0
            print('a[%.2f,%.2f] h[%.2f,%.2f] g1=%.2f SB=%.2f ch=%.2f kap=%.3f SH=%.3f cu=%.3f Dmin=%.3e Dt=%.2e cD=%.3e %s'
                  % (al, ah, hl, hh, G1, SB, ch, KA, SH, cu, DM, DT, cD, 'OK' if ok else '--'), flush=True)
