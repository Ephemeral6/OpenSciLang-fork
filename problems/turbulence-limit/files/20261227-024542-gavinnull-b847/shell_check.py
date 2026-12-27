"""Independent check of the Gaussian split of Q=u'^2 low modes on a pipe shell snapshot.

usage: python -I shell_check.py SHELL.q.gz PROFILE.dat r_over_R Re_tau NSURR OUT.npz
Reads the Plot3D function file (Fortran sequential, little endian, gzip; record 1 =
4 int32, record 2 = (Nth+1)*Nz float32, theta fastest, last theta = first).
"""
import sys, gzip, json, hashlib
import numpy as np
from scipy import fft as sfft

fn, prof, rR, ret, nsurr, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]

h = hashlib.sha256(open(fn, 'rb').read()).hexdigest()
with gzip.open(fn, 'rb') as f:
    raw = f.read()
pos = 0
def rec():
    global pos
    n = int(np.frombuffer(raw, '<i4', 1, pos)[0]); pos += 4
    if n < 0:
        raise SystemExit('sub-records not expected for float32 B-F')
    b = raw[pos:pos + n]; pos += n
    n2 = int(np.frombuffer(raw, '<i4', 1, pos)[0]); pos += 4
    assert n == n2
    return b
dims = np.frombuffer(rec(), '<i4')
nt1, _, nz, _ = [int(x) for x in dims]
data = np.frombuffer(rec(), '<f4')
assert data.size == nt1 * nz and pos == len(raw)
U = data.reshape(nz, nt1).astype(np.float64)
dupdiff = float(np.abs(U[:, -1] - U[:, 0]).max())
U = U[:, :-1]
nt = nt1 - 1
N = nz * nt
Ubar = U.mean()
u = U - Ubar
del U, data, raw
v1 = float((u * u).mean())

# profile: col1 y+, col2 U+, col4 axial variance
rows = []
for line in open(prof):
    p = line.split()
    try:
        rows.append([float(x) for x in p])
    except ValueError:
        pass
L = min(len(r) for r in rows)
A = np.array([r[:L] for r in rows])
yp = (1 - rR) * ret
o = np.argsort(A[:, 0])
vprof = float(np.interp(yp, A[o, 0], A[o, 3]))
Uprof = float(np.interp(yp, A[o, 0], A[o, 1]))

MM, NN = 16, 32   # saved low-mode window: |m|<=MM (axial), |n|<=NN (azimuthal)
def lowwin(F):
    mi = np.r_[0:MM + 1, -MM:0] % nz
    ni = np.r_[0:NN + 1, -NN:0] % nt
    return F[np.ix_(mi, ni)]   # index [m, n] with negative indices wrapped like FFT

def split(u):
    uh = sfft.fft2(u, workers=1) / N
    P = (uh.real ** 2 + uh.imag ** 2)
    Qh = sfft.fft2(u * u, workers=1) / N
    M = np.abs(Qh) ** 2
    G0 = float((P * P).sum())
    P4 = float((P ** 4).sum())
    # sum_q P_q P_{k-q}: circular convolution via real FFTs
    Pf = sfft.rfft2(P, workers=1)
    conv = sfft.irfft2(Pf * Pf, s=P.shape, workers=1)
    G = 2 * conv
    return uh, P, Qh, M, G, G0, P4

uh, P, Qh, M, G, G0, P4 = split(u)
res = dict(file=fn.split('/')[-1], sha256=h, nt=nt, nz=nz, dupdiff=dupdiff, Ubar=float(Ubar), v1=v1,
           yplus=yp, vprof=vprof, Uprof=Uprof, d=v1 - vprof, dU=float(Ubar) - Uprof, G0=G0, P4=P4)
# Neff: half-plane effective number of modes in G0 = sum P^2 (pairs q,-q identical)
res['Neff_full'] = G0 ** 2 / P4
# azimuthal energy of the snapshot, E(n) = sum_m P(m,n)+P(m,-n), n=1..64
En = np.array([P[:, n].sum() + P[:, -n].sum() for n in range(1, 65)])
Em0 = np.array([P[0, n] + P[0, -n] for n in range(1, 65)])
# top contributors to G0 (full plane; each mode appears with its conjugate)
flat = (P * P).ravel()
idx = np.argpartition(flat, -40)[-40:]
idx = idx[np.argsort(flat[idx])[::-1]]
top = [(int(i // nt), int(i % nt), float(flat[i])) for i in idx]
np.savez(out.replace('.npz', '_main.npz'), uh=lowwin(uh), Qh=lowwin(Qh), M=lowwin(M), G=lowwin(G), En=En, Em0=Em0,
         top=np.array(top))

# phase-randomised surrogates: same |u_hat|, random phases (Hermitian), Gaussian by construction
rng = np.random.default_rng(12345)
sur = []
amp = np.sqrt(P)
del uh, Qh, M, G
for s in range(nsurr):
    ph = sfft.fft2(rng.standard_normal(P.shape), workers=1)   # Hermitian random phases
    ph /= np.abs(ph)
    us = sfft.ifft2(amp * ph, workers=1).real * N   # |us_hat| = |u_hat| exactly
    us -= us.mean()
    _, Ps, Qhs, Ms, Gs, G0s, _ = split(us)
    sur.append(dict(M=lowwin(Ms), G=lowwin(Gs), Qbar=float((us * us).mean()), G0=G0s))
if nsurr:
    np.savez(out.replace('.npz', '_sur.npz'), M=np.array([s['M'] for s in sur]), G=np.array([s['G'] for s in sur]),
             Qbar=np.array([s['Qbar'] for s in sur]), G0=np.array([s['G0'] for s in sur]))
json.dump(res, open(out.replace('.npz', '.json'), 'w'), indent=1)
print(json.dumps(res))
