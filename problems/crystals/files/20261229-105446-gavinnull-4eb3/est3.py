"""Numerical (float) scan: how far could the height window of the argument be widened?"""
import numpy as np
from scipy.special import kv, gamma
def rec(a, rmax=10):
    K0 = 4*np.pi/(np.sqrt(3)*a)
    b1 = K0*np.array([np.sqrt(3)/2, -0.5]); b2 = K0*np.array([0.0, 1.0])
    return np.array([m*b1+n*b2 for m in range(-rmax, rmax+1) for n in range(-rmax, rmax+1) if (m, n) != (0, 0)])
def F(s, K, z):
    return 2*np.pi/gamma(s)*(K/(2*z))**(s-1)*kv(s-1, K*z)
def parts(a, z, ks):
    A = np.sqrt(3)*a*a/2; K = np.linalg.norm(ks, axis=1)
    c = (F(6, K, z)-2*F(3, K, z))/A
    c2 = (-12*F(7, K, z)+168*z*z*F(8, K, z)+12*F(4, K, z)-96*z*z*F(5, K, z))/A
    M2 = (np.pi/A)*(22*z**-12-20*z**-6)
    return K, c, c2, M2
def window(hl, hh, al=0.96, ah=0.99):
    g1 = 1e9; kap = 1e9; SB = 0; SH = 0; dmin = 1e9; dt = 0
    for a in np.linspace(al, ah, 4):
        ks = rec(a); w = a*np.array([1.5, np.sqrt(3)/2])/3
        cw = np.cos(ks@w)
        for h in np.linspace(hl, hh, 9):
            K, c, c2, M2 = parts(a, h, ks)
            g1 = min(g1, M2+np.sum(c2*cw))
            U0 = np.sum(c*cw)
            for th in np.linspace(0, np.pi/3, 13):
                d = np.array([np.cos(th), np.sin(th)])
                for rr in np.linspace(0.02, 1, 50):
                    u = rr*a/np.sqrt(3)*d; p = w+u
                    M = np.array([[a, a/2], [0, a*np.sqrt(3)/2]]); lam = np.linalg.solve(M, p)
                    if lam.min() < -1e-12 or lam.sum() > 1+1e-12: continue
                    kap = min(kap, (np.sum(c*np.cos(ks@p))-U0)/(u@u))
        for z in np.linspace(2*hl, 2*hh, 9):
            K, c, c2, M2 = parts(a, z, ks)
            dmin = min(dmin, np.sum(c*(cw-1)))
    for j in range(2, 25):
        Bj = 0; Hj = 0; Dj = 0
        for a in (al, ah):
            ks = rec(a, 6); w = a*np.array([1.5, np.sqrt(3)/2])/3; cw = np.cos(ks@w)
            for z in np.linspace(hl*j, hh*j, 7):
                K, c, c2, M2 = parts(a, z, ks)
                Bj = max(Bj, -(M2+np.sum(c2)), -(M2+np.sum(c2*cw)))
                Hj = max(Hj, 0.5*np.sum(K*K*np.abs(c)))  # ring identity: sum (k.e)^2 = K^2/2 per k
                Dj = max(Dj, abs(np.sum(c*(cw-1))))
        SB += j*j*Bj; SH += j*j*Hj
        if j >= 3: dt += (j-1)*Dj
    return dict(gamma1=g1, SB=SB, ch=(g1-SB)/2, kappa=kap, SH=SH, cu=kap-SH/2, Dmin=dmin, Dtail=dt, cD=dmin-dt)
for hl, hh in [(0.76, 0.83), (0.74, 0.86), (0.72, 0.90), (0.70, 0.95), (0.68, 1.0), (0.76, 1.0)]:
    r = window(hl, hh)
    print(hl, hh, ' '.join('%s=%.4g' % kv_ for kv_ in r.items()))
# positive control: Fourier form of U(w,h) against a direct real-space sum (radius 60 lattice steps)
def Ureal(s, z, a, R=60):
    e1 = np.array([1.0, 0]); e2 = np.array([0.5, np.sqrt(3)/2]); t = 0
    for i in range(-R, R+1):
        j = np.arange(-R, R+1)
        x = a*(i*e1[None, :]+j[:, None]*e2[None, :]) + s
        r2 = (x**2).sum(1)+z*z
        t += np.sum(r2**-6-2*r2**-3)
    return t
a, h = 0.97, 0.8
ks = rec(a, 14); w = a*np.array([1.5, np.sqrt(3)/2])/3
K, c, c2, M2 = parts(a, h, ks)
A = np.sqrt(3)*a*a/2
Uf = (np.pi/A)*(h**-10/5-h**-4)+np.sum(c*np.cos(ks@w))
Ur = Ureal(w, h, a)
print('control U(w,0.8), a=0.97: Fourier %.10f  real-space(R=60) %.10f  diff %.2e  expected tail -(pi/A)/(60a)^4 = %.2e'
      % (Uf, Ur, Uf-Ur, -(np.pi/A)/(60*a)**4))