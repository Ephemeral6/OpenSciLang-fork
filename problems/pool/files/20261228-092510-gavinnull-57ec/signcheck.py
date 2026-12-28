"""Sign check of arXiv:2512.01288v3, eq (2) vs eq (26b), with a synthetic portrait.

lnLambda(phi0, D) is evaluated directly from eqs (2), (7c), (11). Finite differences
of lnLambda are compared with the chain-rule expressions using eq (27a)/(27b)
together with either dphi_a/dD = +kF(nu^-2 - nuref^-2) (eq 26b as printed) or
dphi_a/dD = -kF(nu^-2 - nuref^-2) (differentiating eq 2).
Only numpy is used; seed fixed.
"""
import numpy as np

rng = np.random.default_rng(12345)
Nbin, Nchan = 256, 16
nu = np.linspace(300.0, 500.0, Nchan)      # MHz
kappa = 1.0 / 2.41e-4                      # s MHz^2 / (pc cm^-3)
Fbar = 1.0 / 4.93e-3                       # Hz
kF = kappa * Fbar                          # cycles MHz^2 / (pc cm^-3)
nuref0 = 400.0
phi0_true, D_true = 0.01, 1.0e-3

ph = np.arange(Nbin) / Nbin
k = np.arange(1, Nbin // 2 + 1)

def template(n):
    w = 0.02 * (n / 400.0) ** -0.3
    p = np.exp(-0.5 * ((ph - 0.5) / w) ** 2) + 0.3 * np.exp(-0.5 * ((ph - 0.56) / (1.5 * w)) ** 2)
    return np.fft.fft(p)[1:Nbin // 2 + 1]   # DFT convention exp(-2 pi i k j / N)

Tt = np.array([template(n) for n in nu])
amp = 1.0 + 0.5 * np.sin(nu / 40.0)

def phis(phi0, D, nuref):                  # eq (2)
    return phi0 - kF * D * (nu ** -2 - nuref ** -2)

ptrue = phis(phi0_true, D_true, nuref0)
noise = (rng.normal(size=Tt.shape) + 1j * rng.normal(size=Tt.shape)) * 3.0
Pt = amp[:, None] * Tt * np.exp(-2j * np.pi * k[None, :] * ptrue[:, None]) + noise  # eq (5)

U = np.sum(np.abs(Pt) ** 2, axis=1)
V = np.sum(np.abs(Tt) ** 2, axis=1)
X = Pt * np.conj(Tt)

def WW(pa):
    e = X * np.exp(2j * np.pi * k[None, :] * pa[:, None])
    W = np.sum(e.real, axis=1)                                  # eq (7c)
    W1 = -2 * np.pi * np.sum(k * e.imag, axis=1)                # eq (28a)
    W2 = -4 * np.pi ** 2 * np.sum(k ** 2 * e.real, axis=1)      # eq (28b)
    return W, W1, W2

def lnL(phi0, D, nuref):                                        # eq (11)
    W, _, _ = WW(phis(phi0, D, nuref))
    return -(Nbin - 1) / 2 * np.sum(np.log(U - W ** 2 / V))

def per_channel(phi0, D, nuref):
    W, W1, W2 = WW(phis(phi0, D, nuref))
    S = U * V - W ** 2
    g = (Nbin - 1) * W * W1 / S                                         # eq (27a)
    h = (Nbin - 1) * (W1 ** 2 * (U * V + W ** 2) + W * W2 * S) / S ** 2  # eq (27b)
    return g, h

x = nu ** -2 - nuref0 ** -2
# evaluation point slightly off the maximum so that first derivatives are non-zero
p0, D0 = phi0_true + 2e-4, D_true + 3e-5
hp, hD = 1e-6, 1e-8
g, h = per_channel(p0, D0, nuref0)

fd_dphi0 = (lnL(p0 + hp, D0, nuref0) - lnL(p0 - hp, D0, nuref0)) / (2 * hp)
fd_dD = (lnL(p0, D0 + hD, nuref0) - lnL(p0, D0 - hD, nuref0)) / (2 * hD)
fd_cross = (lnL(p0 + hp, D0 + hD, nuref0) - lnL(p0 + hp, D0 - hD, nuref0)
            - lnL(p0 - hp, D0 + hD, nuref0) + lnL(p0 - hp, D0 - hD, nuref0)) / (4 * hp * hD)
fd_DD = (lnL(p0, D0 + hD, nuref0) - 2 * lnL(p0, D0, nuref0) + lnL(p0, D0 - hD, nuref0)) / hD ** 2

print("control  dlnL/dphi0  FD = %.6e   chain(dphi/dphi0=1) = %.6e" % (fd_dphi0, g.sum()))
print("dlnL/dD     FD = %.6e" % fd_dD)
print("   chain with eq(26b) sign (+kF x) = %.6e" % np.sum(g * kF * x))
print("   chain with d(eq 2)/dD   (-kF x) = %.6e" % np.sum(-g * kF * x))
print("d2lnL/dDdphi0 FD = %.6e" % fd_cross)
print("   eq (29) as printed (+kF sum h x) = %.6e" % (kF * np.sum(h * x)))
print("   sign from eq (2)   (-kF sum h x) = %.6e" % (-kF * np.sum(h * x)))
print("d2lnL/dD2 FD = %.6e   kF^2 sum h x^2 (sign-independent) = %.6e" % (fd_DD, kF ** 2 * np.sum(h * x ** 2)))

# eq (30): nuref_bar zeroes the cross term irrespective of the sign of (26b)
nb = np.sqrt(np.sum(h) / np.sum(h * nu ** -2))
q0 = p0 + kF * D0 * (nuref0 ** -2 - nb ** -2)   # same channel phases phi_a as at (p0, D0, 400 MHz)
fd_cross_nb = (lnL(q0 + hp, D0 + hD, nb) - lnL(q0 + hp, D0 - hD, nb)
               - lnL(q0 - hp, D0 + hD, nb) + lnL(q0 - hp, D0 - hD, nb)) / (4 * hp * hD)
print("eq (30) nuref_bar = %.4f MHz ; FD cross derivative there = %.3e (vs %.3e at 400 MHz)"
      % (nb, fd_cross_nb, fd_cross))
