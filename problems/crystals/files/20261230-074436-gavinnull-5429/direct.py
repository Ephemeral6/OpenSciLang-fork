"""Direct 3-D sum of -2E for the two-atom crystal with layer data (a,b,m,h,h'), steps p=q=(1/2,1/2)
in plane coordinates (so p+q is in P and the period is vertical). Floating point, cutoff RC plus
continuum tail. Usage: python direct.py a b m h h' [RC]"""
import sys, numpy as np
a, b, m, h, hp = map(float, sys.argv[1:6])
RC = float(sys.argv[6]) if len(sys.argv) > 6 else 14.0
H = h + hp
u = np.array([np.sqrt(a), 0, 0]); vx = m / np.sqrt(a); v = np.array([vx, np.sqrt(b - vx * vx), 0])
c3 = np.array([0, 0, H]); t = 0.5 * (u + v) + np.array([0, 0, h])
N = int(RC / min(np.sqrt(0.75 * a), H)) + 2
r = np.arange(-N, N + 1)
I, J, K = np.meshgrid(r, r, r, indexing='ij')
L = I.ravel()[:, None] * u + J.ravel()[:, None] * v + K.ravel()[:, None] * c3
tot = 0.0
for shift in (np.zeros(3), t):
    s = ((L + shift) ** 2).sum(1)
    s = s[(s > 1e-12) & (s <= RC * RC)]
    tot += (2 / s**3 - 1 / s**6).sum()
vol = abs(np.linalg.det(np.array([u, v, c3])))
tot += 2 * (4 * np.pi * 2 / (3 * RC**3)) / vol   # tail of 2 r^-6 for both sublattices
print('-2E = %.6f   -E = %.6f   (cutoff %.0f)' % (tot, tot / 2, RC))
