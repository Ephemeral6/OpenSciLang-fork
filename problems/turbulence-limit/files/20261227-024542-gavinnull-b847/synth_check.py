"""Synthetic controls for the Gaussian split.  usage: python -I synth_check.py NREAL
gauss: anisotropic Gaussian field with a strong, axially long large-scale part.
am:    u = uL + us*(1 + a*uL/sL)  (amplitude modulation, non-Gaussian).
Checks E[M]/E[G] at low modes, E[G0]/Var(Qbar), spread of G0 vs the two SE formulas, and beta."""
import sys
import numpy as np
from scipy import fft as sfft

nreal = int(sys.argv[1]); Nz = Nt = 256; N = Nz * Nt
rng = np.random.default_rng(7)
kz = np.fft.fftfreq(Nz) * Nz; kt = np.fft.fftfreq(Nt) * Nt
KZ, KT = np.meshgrid(kz, kt, indexing='ij')
specS = np.exp(-((KZ / 40) ** 2 + (KT / 60) ** 2))                     # small scales
specL = np.exp(-((KZ / 1.5) ** 2 + (KT / 4) ** 2)); specL[0, 0] = 0      # long in z, few azimuthal modes
def field(spec):
    w = sfft.fft2(rng.standard_normal((Nz, Nt)))
    f = sfft.ifft2(w * np.sqrt(spec)).real
    return f / np.sqrt(spec.sum() / N)   # fixed (ensemble) normalisation, unit variance on average
def split(u):
    u = u - u.mean()
    uh = sfft.fft2(u) / N; P = np.abs(uh) ** 2
    Qh = sfft.fft2(u * u) / N
    Pf = sfft.rfft2(P); G = 2 * sfft.irfft2(Pf * Pf, s=P.shape)
    return uh, Qh, np.abs(Qh) ** 2, G, (P * P).sum(), (P ** 4).sum(), (u * u).mean()
Z4 = [(m, 0) for m in range(1, 5)]; A4 = [(0, n) for n in range(1, 5)]
FIT = [(m, 0) for m in range(1, 9)] + [(m, n) for n in range(1, 5) for m in range(-8, 9)]
for kind in ('gauss', 'am'):
    acc = {k: [] for k in ('Mz', 'Gz', 'Ma', 'Ga', 'G0', 'P4', 'Qb', 'beta')}
    for r in range(nreal):
        uL, us = field(specL), field(specS)
        if kind == 'gauss':
            u = 0.8 * uL + us
        else:
            u = 0.8 * uL + us * (1 + 0.4 * uL)
        uh, Qh, M, G, G0, P4, Qb = split(u)
        acc['Mz'].append(np.mean([M[m, n] for m, n in Z4])); acc['Gz'].append(np.mean([G[m, n] for m, n in Z4]))
        acc['Ma'].append(np.mean([M[m, n] for m, n in A4])); acc['Ga'].append(np.mean([G[m, n] for m, n in A4]))
        a = np.array([uh[m, n] for m, n in FIT]); b = np.array([Qh[m, n] for m, n in FIT])
        acc['beta'].append(((np.conj(a) * b).sum() / (np.abs(a) ** 2).sum()).real)
        acc['G0'].append(G0); acc['P4'].append(P4); acc['Qb'].append(Qb)
    A = {k: np.array(v) for k, v in acc.items()}
    varQ = A['Qb'].var(ddof=1)
    print(f'{kind}: nreal {nreal}')
    print(f"  E[M]/E[G] z(m1-4) {A['Mz'].mean()/A['Gz'].mean():.3f}  az(n1-4) {A['Ma'].mean()/A['Ga'].mean():.3f}")
    print(f"  E[G0]/Var(Qbar) {A['G0'].mean()/varQ:.3f}   anisotropy measured {A['Ma'].mean()/A['Mz'].mean():.2f} gaussian {A['Ga'].mean()/A['Gz'].mean():.2f}")
    print(f"  observed rel. spread of G0 {A['G0'].std(ddof=1)/A['G0'].mean():.3f}; formula sqrt(5/3*P4)/G0 {np.mean(np.sqrt(5/3*A['P4'])/A['G0']):.3f}; sqrt(5/6*P4)/G0 {np.mean(np.sqrt(5/6*A['P4'])/A['G0']):.3f}; Neff_full {np.mean(A['G0']**2/A['P4']):.1f}")
    print(f"  beta {A['beta'].mean():.3f} +- {A['beta'].std(ddof=1):.3f}")
    if kind == 'gauss':   # exact Gaussian rel. SE of G0 from the true spectrum (q,-q counted as one mode)
        E = 0.64 * specL / specL.sum() + specS / specS.sum()
        print(f"  exact rel. SE of G0 from true spectrum sqrt(10*sum E^4)/sum E^2 = {np.sqrt(10 * (E**4).sum()) / (E**2).sum():.3f}; true Neff_full (sumE^2)^2/sumE^4 = {(E**2).sum()**2/(E**4).sum():.1f}")
