# Independent check of norm budget for i psi_t + 1/4 psi_xx + V(t) x^2 psi + i g psi = 0,
# psi(x,0) = exp(-x^2/2).
# (a) Gaussian ansatz psi = exp(A x^2 + C) -> A = i u'/u with u'' = V u, u(0)=1, u'(0)=i/2;
#     N(t) = sqrt(pi/(-2 Re A)) * exp(-2 g t) / |u| = sqrt(pi) exp(-2 g t) / sqrt(2 W),
#     W = Im(u' conj(u)), W' = Im(V) |u|^2.  u is written exactly with complex Airy functions.
# (b) Split-step Fourier on a grid (no Gaussian assumption), norm by trapezoid sum.
import mpmath as mp
import numpy as np

mp.mp.dps = 30


def airy_u(c, sgn=1):
    # sgn=+1: u'' = (t + c) u, basis Ai(t + c), Bi(t + c)
    # sgn=-1: u'' = (c - t) u, basis Ai(c - t), Bi(c - t)
    if sgn == 1:
        F = lambda t: (mp.airyai(t + c), mp.airybi(t + c))
        dF = lambda t: (mp.airyai(t + c, 1), mp.airybi(t + c, 1))
    else:
        F = lambda t: (mp.airyai(-(t - c)), mp.airybi(-(t - c)))
        dF = lambda t: (-mp.airyai(-(t - c), 1), -mp.airybi(-(t - c), 1))
    f0, df0 = F(0), dF(0)
    # coefficients so that u(0) = 1, u'(0) = i/2
    M = mp.matrix([[f0[0], f0[1]], [df0[0], df0[1]]])
    k = mp.lu_solve(M, mp.matrix([1, mp.mpc(0, 0.5)]))
    u = lambda t: k[0] * F(t)[0] + k[1] * F(t)[1]
    du = lambda t: k[0] * dF(t)[0] + k[1] * dF(t)[1]
    return u, du


def static_u(v):
    w = mp.sqrt(mp.mpc(v))
    u = lambda t: mp.cosh(w * t) + mp.mpc(0, 0.5) * mp.sinh(w * t) / w
    du = lambda t: w * mp.sinh(w * t) + mp.mpc(0, 0.5) * mp.cosh(w * t)
    return u, du


def N_of(u, du, g, t):
    t = mp.mpf(t)
    U, dU = u(t), du(t)
    A = mp.mpc(0, 1) * dU / U
    W = mp.im(dU * mp.conj(U))
    if mp.re(A) >= 0:
        return None, A, W
    return mp.sqrt(mp.pi / (-2 * mp.re(A))) * mp.exp(-2 * g * t) / abs(U), A, W


cases = {
    'P0 V=t': (airy_u(0, 1), 0.0, lambda t: t),
    'P1 V=-t': (airy_u(0, -1), 0.0, lambda t: -t),
    'P2 V=1': (static_u(1), 0.0, lambda t: 1.0),
    'P3 V=t+0.1i': (airy_u(mp.mpc(0, 0.1), 1), 0.0, lambda t: t + 0.1j),
    'P4 V=t,g=0.1': (airy_u(0, 1), 0.1, lambda t: t),
    'P5 V=t-0.1i': (airy_u(mp.mpc(0, -0.1), 1), 0.0, lambda t: t - 0.1j),
}

print('(a) exact Gaussian/Airy, 30 digits; sqrt(pi) =', mp.nstr(mp.sqrt(mp.pi), 15))
for name, ((u, du), g, V) in cases.items():
    # check ODE residual u''-V u at t=1.3 by numerical derivative
    r = mp.diff(du, 1.3) - mp.mpc(V(1.3)) * u(1.3)
    row = [name, 'ode_res=%s' % mp.nstr(abs(r), 3)]
    for t in (0.5, 1.0, 1.5, 2.0):
        N, A, W = N_of(u, du, g, t)
        row.append('N(%g)=%s' % (t, 'leaves L2' if N is None else mp.nstr(N, 13)))
    print(' | '.join(row))
    N2, A2, W2 = N_of(u, du, g, 2.0)
    if N2 is not None:
        print('   N(2)-N(0) = %s' % mp.nstr(N2 - mp.sqrt(mp.pi), 6))

print('P4 analytic sqrt(pi)exp(-0.4) =', mp.nstr(mp.sqrt(mp.pi) * mp.exp(-0.4), 16))
(u5, du5) = cases['P5 V=t-0.1i'][0]
ReA = lambda t: mp.re(mp.mpc(0, 1) * du5(t) / u5(t))
for t in ('1.9603', '1.9604'):
    print('P5 Re A(%s) = %s' % (t, mp.nstr(ReA(mp.mpf(t)), 6)))
tstar = mp.findroot(ReA, mp.mpf('1.96035'))
print('P5 first Re A = 0 at t* =', mp.nstr(tstar, 15))
# monotonic check that Re A < 0 on [0, t*): sample
print('P5 max Re A on [0, 0.999 t*] (2000 samples) =',
      mp.nstr(max(ReA(tstar * k / 2000 * mp.mpf('0.999')) for k in range(2001)), 6))
for name in ('P3 V=t+0.1i', 'P4 V=t,g=0.1'):
    (u, du), g, V = cases[name]
    vals = [N_of(u, du, g, 2 * k / 200)[0] for k in range(201)]
    print(name, 'strictly decreasing on 201-pt grid of [0,2]:', all(vals[i + 1] < vals[i] for i in range(200)))

# side lead: first zero of nu'' + t nu = 0, nu(0)=0, nu'(0)=1 ; nu = c1 Ai(-t) + c2 Bi(-t)
f = lambda t: mp.airybi(0) * mp.airyai(-t) - mp.airyai(0) * mp.airybi(-t)
z = mp.findroot(f, 2.67)
j = mp.besseljzero(mp.mpf(1) / 3, 1)
print('first zero nu\'\'+t nu=0: %s ; (1.5 j_{1/3,1})^(2/3) = %s ; j_{1/3,1} = %s' % (
    mp.nstr(z, 16), mp.nstr((1.5 * j) ** (mp.mpf(2) / 3), 16), mp.nstr(j, 16)))

# (b) split-step Fourier, Strang splitting
print('(b) split-step Fourier grid')
L, M, nt, T = 160.0, 8192, 8000, 2.0
x = (np.arange(M) - M // 2) * (L / M)
k = 2 * np.pi * np.fft.fftfreq(M, d=L / M)
dt = T / nt
kin = np.exp(-1j * 0.25 * k ** 2 * dt)  # psi_t = (i/4) psi_xx
grid_cases = [('P0', lambda t: t, 0.0), ('P1', lambda t: -t, 0.0), ('P2', lambda t: 1.0, 0.0),
              ('P3', lambda t: t + 0.1j, 0.0), ('P4', lambda t: t, 0.1)]
for name, V, g in grid_cases:
    psi = np.exp(-x ** 2 / 2).astype(complex)
    dx = L / M
    t = 0.0
    for n in range(nt):
        # potential half step: psi_t = i V x^2 psi - g psi; midpoint V for half steps
        psi *= np.exp((1j * V(t + dt / 4) * x ** 2 - g) * dt / 2)
        psi = np.fft.ifft(kin * np.fft.fft(psi))
        psi *= np.exp((1j * V(t + 3 * dt / 4) * x ** 2 - g) * dt / 2)
        t += dt
    N = np.sum(np.abs(psi) ** 2) * dx
    edge = np.max(np.abs(psi[np.abs(x) > 0.45 * L]) ** 2)
    print('%s grid N(2) = %.12f  (edge |psi|^2 max %.1e)' % (name, N, edge))
