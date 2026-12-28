"""Independent check of Koufidis & McCall, arXiv:2502.12166v3 (PRD 112, 104033):
Eq.(9) [arXiv Eq.(7)] closed form, and the coupled-wave system Eq.(8) [arXiv Eq.(6)],
d_u A = W A, W = L^{-1} S, with the Fig. 2 parameters. Units: c = 1, lengths in m.
"""
import mpmath as mp

mp.mp.dps = 60
dn = mp.mpf('0.14')
lam0 = mp.mpf('352.94e-9')
Lam = mp.mpf('176.47e-9')
hs = mp.mpf('1e-17')
thr = mp.mpf('1e-10')

w0 = 2 * mp.pi / lam0
Om = 2 * mp.pi / Lam
print('Omega/omega0 =', mp.nstr(Om / w0, 10))

# Eq.(9) closed form with |lambda_(+-1)|, omega_(+-1) = omega0 +- Omega
for j in (-1, 1):
    wj = w0 + j * Om
    lamj = 2 * mp.pi / abs(wj)
    Lc = 1 / (2 * dn) * (lam0 / lamj) * (Lam / hs) * mp.sqrt(thr)
    print('Eq9  j=%+d  omega_j/omega0=%s  L_c=%s m' % (j, mp.nstr(wj / w0, 6), mp.nstr(Lc, 8)))


def build_W(wm, wp, Hp, Hx):
    Sp = mp.matrix([[Hp, Hx], [Hx, -Hp]])
    Spc = mp.matrix([[mp.conj(Hp), mp.conj(Hx)], [mp.conj(Hx), -mp.conj(Hp)]])
    I2 = mp.eye(2)
    Z = mp.zeros(2, 2)
    q = Om / 4
    blocksL = [[wm * I2, q * Spc, Z], [-q * Sp, w0 * I2, q * Spc], [Z, q * Sp, wp * I2]]
    pre = 1j * dn * Om / 4
    blocksS = [[Z, -w0 * Spc, Z], [wm * Sp, Z, -wp * Spc], [Z, w0 * Sp, Z]]
    Lm = mp.zeros(6, 6)
    Sm = mp.zeros(6, 6)
    for a in range(3):
        for b in range(3):
            for r in range(2):
                for c in range(2):
                    Lm[2 * a + r, 2 * b + c] = blocksL[a][b][r, c]
                    Sm[2 * a + r, 2 * b + c] = pre * blocksS[a][b][r, c]
    return mp.inverse(Lm) * Sm


def ratios(W, u, A0):
    A = mp.expm(W * u) * A0
    I0 = abs(A[2]) ** 2 + abs(A[3]) ** 2
    Im = abs(A[0]) ** 2 + abs(A[1]) ** 2
    Ip = abs(A[4]) ** 2 + abs(A[5]) ** 2
    return Im / I0, Ip / I0


def crossing(W, A0, idx):
    f = lambda lu: mp.log10(ratios(W, mp.power(10, lu), A0)[idx]) + 10
    return mp.power(10, mp.findroot(f, mp.mpf(6)))


# omega_(-1) signed (= -omega0, as in Eq.(5) for Omega = 2 omega0) and unsigned (+omega0)
for label, wm in (('signed w(-1)=-w0', w0 - Om), ('|w(-1)|=+w0', abs(w0 - Om))):
    wp = w0 + Om
    for pol, Hp, Hx in (('plus', hs, 0), ('cross', 0, hs), ('both', hs, hs)):
        W = build_W(wm, wp, mp.mpf(Hp), mp.mpf(Hx))
        for inc, A0 in (('x', mp.matrix([0, 0, 1, 0, 0, 0])), ('y', mp.matrix([0, 0, 0, 1, 0, 0]))):
            Lm1 = crossing(W, A0, 0)
            Lp1 = crossing(W, A0, 1)
            print('%-17s pol=%-5s inc=%s  L(-1)=%s m  L(+1)=%s m  L(+1)/L(-1)=%s' % (
                label, pol, inc, mp.nstr(Lm1, 6), mp.nstr(Lp1, 6), mp.nstr(Lp1 / Lm1, 6)))

# sample curve (plus pol, x incident, signed) for comparison with Fig. 2 axes
W = build_W(w0 - Om, w0 + Om, hs, mp.mpf(0))
A0 = mp.matrix([0, 0, 1, 0, 0, 0])
for L in ('1e4', '1e5', '5e5', '1e6', '2e6', '1e7'):
    rm, rp = ratios(W, mp.mpf(L), A0)
    print('L=%s m  I(-1)/I0=%s  I(+1)/I0=%s' % (L, mp.nstr(rm, 5), mp.nstr(rp, 5)))
