#!/usr/bin/env python3
"""Synthetic controls for gauss_split.analyse (same code path as the data).
Periodic 2-D fields on Lz=15 x Ltheta=2pi (units R), 256 x 256 points.
  gauss   : u = us + uL, independent Gaussian small/large-scale parts (positive control)
  am      : u = uL + us (1 + a uL/sd)        isotropic-ish amplitude modulation (negative)
  am_m0   : u = uL + us (1 + a g(theta)/sd)  modulation uniform along z (m = 0 only)
  *_c     : same, but the large-scale spectrum keeps its k = 0 value (zero mode present;
            the field mean is still removed in the analysis, as for the data)
Expected linear-modulation coefficient for 'am': beta = 2 a E[us^2]/sd = 2*0.4*2.4^2/0.8 = 5.76.
True Var(Qbar) = variance over realisations of the sample variance (field mean removed).
Usage: python -I controls_gauss.py [NREAL]
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import gauss_split as gs

NR = int(sys.argv[1]) if len(sys.argv) > 1 else 400
nz = nt = 256
Lz = 15.0
kz = 2 * np.pi * np.fft.fftfreq(nz, d=Lz / nz)
kt = np.fft.rfftfreq(nt, d=1.0 / nt)          # integer azimuthal wavenumber n
KZ, KT = np.meshgrid(kz, kt, indexing='ij')
Es = np.exp(-((KT - 12.0) / 5.0) ** 2) / (1 + (KZ / 3.0) ** 2)     # streak-like
EL = np.exp(-(KT / 2.0) ** 2) / (1 + (KZ / 0.8) ** 2)              # large scale
ELc = EL.copy()      # '_c' variants: large-scale spectrum continuous at k = 0
for E in (Es, EL):
    E[0, 0] = 0.0
rng = np.random.default_rng(20261227)


def field(E, sd):
    # fixed (ensemble) scaling: sample variance is NOT forced, so Var(Qbar) is genuine
    w = rng.standard_normal((nz, nt))
    u = np.fft.irfft2(np.fft.rfft2(w) * np.sqrt(E), s=(nz, nt))
    wts = np.full(E.shape[1], 2.0); wts[0] = 1.0; wts[-1] = 1.0
    ens_var = float((E * wts).sum()) / (nz * nt)   # E|u|^2 for unit white noise
    return u * (sd / np.sqrt(ens_var))


def gen(kind):
    cont = kind.endswith('_c')
    kind = kind[:-2] if cont else kind
    EL_ = ELc if cont else EL
    us = field(Es, 2.4)
    uL = field(EL_, 0.8)
    if kind == 'gauss':
        return us + uL
    if kind == 'am':
        return uL + us * (1 + 0.4 * uL / 0.8)
    if kind == 'am_m0':
        g = field(np.where(KZ == 0, EL_, 0.0), 0.8)   # depends on theta only
        return uL + us * (1 + 0.4 * g / 0.8)
    raise ValueError(kind)


MZ = gs.MZ


def beta_fit(r, nmax=4, mmax=8):
    """Least-squares Qhat_k ~ beta * uhat_k over 0<=n<=nmax, |m|<=mmax, k != 0
    (n = 0 row: m > 0 only, to avoid Hermitian duplicates). Returns beta (real part),
    sum|Q|^2, sum|Q - beta u|^2, sum G over the same modes."""
    U, Q, G = r['Ublk'], r['Qblk'], r['Gblk']
    sel = np.zeros(U.shape, bool)
    sel[MZ - mmax:MZ + mmax + 1, 0:nmax + 1] = True
    sel[MZ - mmax:MZ + 1, 0] = False
    u, q, g = U[sel], Q[sel], G[sel]
    b = ((q * u.conj()).sum() / (np.abs(u) ** 2).sum()).real
    return b, (np.abs(q) ** 2).sum(), (np.abs(q - b * u) ** 2).sum(), g.sum()
print('NREAL', NR, 'grid', nz, nt)
for kind in ('gauss', 'am', 'am_m0', 'gauss_c', 'am_c', 'am_m0_c'):
    Qbar, G0, Mz, Mt, Gz, Gt, Rz, Rt, BETA, LIN = [], [], [], [], [], [], [], [], [], []
    for _ in range(NR):
        r = gs.analyse(gen(kind))
        M, G = r['Mblk'], r['Gblk']
        Qbar.append(r['var']); G0.append(r['G0'])
        Mz.append(M[MZ + 1:MZ + 5, 0].mean()); Mt.append(M[MZ, 1:5].mean())
        Gz.append(G[MZ + 1:MZ + 5, 0].mean()); Gt.append(G[MZ, 1:5].mean())
        Rz.append(Mz[-1] / Gz[-1]); Rt.append(Mt[-1] / Gt[-1])
        BETA.append(beta_fit(r)[0])
        LIN.append(r['G0'] + BETA[-1] ** 2 * r['Ubar'] ** 2)   # field mean = zero-mode of u
    true = np.var(Qbar, ddof=1)
    f = lambda x: np.mean(x) / true
    print('== %-6s true Var(Qbar)=%.4e' % (kind, true))
    print('   ratio to truth: G0 %.3f | measured z m1-4 %.3f  theta n1-4 %.3f | Gaussian z %.3f theta %.3f'
          % (f(G0), f(Mz), f(Mt), f(Gz), f(Gt)))
    print('   mean R_z %.3f  mean R_theta %.3f   (mean over realisations of 4-mode ratio)'
          % (np.mean(Rz), np.mean(Rt)))
    print('   linear modulation fit beta: mean %.3f  sd %.3f' % (np.mean(BETA), np.std(BETA)))
    print('   G0 + beta^2 * (field mean)^2, ratio to truth: %.3f' % f(LIN))
    print('   G0 scatter: sd/mean %.3f ; s.e. of truth (chi2 approx) %.3f'
          % (np.std(G0) / np.mean(G0), np.sqrt(2.0 / (NR - 1))))
