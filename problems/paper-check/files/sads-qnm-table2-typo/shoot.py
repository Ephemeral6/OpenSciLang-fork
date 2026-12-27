"""Independent shooting solver for purely imaginary l-electromagnetic QNMs of
Schwarzschild-AdS4 (R=1), Dirichlet psi(r->inf)=0, ingoing at the horizon.

Variables: x = 1/r, psi = exp(-i w r_*) phi, w = -i*Om (Om>0 = damping).
Master eq. V = f l(l+1)/r^2 becomes
    F phi'' + (F' + 2*s*Om) phi' - L phi = 0,  F(x) = 1 + x^2 - rs x^3,
with s=+1 for the ingoing condition (s=-1 is the error-injection 'outgoing' case).
Start: Frobenius series about the horizon x+=1/r+ (regular branch), with every
coefficient multiplied by prod_k (k F1 + 2 s Om)/scale to remove poles, then
integrate numerically (DOP853) to x=0. Mode <=> phi(0)=0.
Run:  python -I shoot.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def setup(rp):
    rs = rp * (1.0 + rp**2)            # f(r+)=0 with R=1
    xp = 1.0 / rp
    kappa = 0.5 * (1.0 / rp + 3.0 * rp)  # f'(r+)/2
    return rs, xp, kappa

def series(rp, Om, s=1, N=40, L=2.0):
    rs, xp, kappa = setup(rp)
    F1 = 2*xp - 3*rs*xp**2          # = -2*kappa
    F2 = 1 - 3*rs*xp
    F3 = -rs
    Fc = {1: F1, 2: F2, 3: F3}
    dF = {0: F1, 1: 2*F2, 2: 3*F3}
    c = 2*s*Om
    scale = 2*kappa
    a = [1.0]
    for k in range(N):
        tot = -L * a[k]
        for j in range(2, k+1):          # F phi'': m + j - 2 = k
            m = k + 2 - j
            if m in Fc:
                tot += Fc[m] * j*(j-1) * a[j]
        for j in range(1, k+1):          # F' phi': m + j - 1 = k
            m = k + 1 - j
            if m in dF:
                tot += dF[m] * j * a[j]
        fac = ((k+1)*F1 + c) / scale     # pole removal (entire in Om)
        a = [v * fac for v in a]
        a.append(-tot / ((k+1)*scale))  # = -tot*fac/den, den=(k+1)((k+1)F1+c)
    return a, xp

def g(rp, Om, s=1, delta=0.05, N=40, L=2.0):
    a, xp = series(rp, Om, s, N, L)
    rs = setup(rp)[0]
    y0 = -delta * xp
    phi0 = sum(v * y0**k for k, v in enumerate(a))
    dphi0 = sum(k * v * y0**(k-1) for k, v in enumerate(a) if k)
    c = 2*s*Om
    def rhs(x, u):
        F = 1 + x*x - rs*x**3
        dF = 2*x - 3*rs*x*x
        return [u[1], (L*u[0] - (dF + c)*u[1]) / F]
    sol = solve_ivp(rhs, [xp + y0, 0.0], [phi0, dphi0], method='DOP853',
                    rtol=1e-13, atol=1e-300)
    return sol.y[0, -1]

def modes(rp, Omax, s=1, step=None):
    _, _, kappa = setup(rp)
    step = step or kappa / 400
    grid = np.arange(step, Omax, step)
    vals = np.array([g(rp, O, s) for O in grid])
    out = []
    for i in range(len(grid)-1):
        if vals[i] == 0 or np.sign(vals[i]) != np.sign(vals[i+1]):
            out.append(brentq(lambda O: g(rp, O, s), grid[i], grid[i+1], xtol=1e-12, rtol=1e-15))
    return out

if __name__ == '__main__':
    for rp, Omax in [(1000, 1600), (50, 160), (100, 620)]:
        _, _, k = setup(rp)
        print(f"r+={rp} kappa={k:.6f}  modes Om:", ["%.7f" % m for m in modes(rp, Omax)])
