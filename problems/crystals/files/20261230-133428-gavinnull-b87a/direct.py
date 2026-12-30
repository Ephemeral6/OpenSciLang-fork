"""Control: direct-space S(L) and X(L,f) by brute force (cutoff R, continuum tail beyond R) in float."""
import numpy as np, sys
a, b, m, s1, s2, H = [float(x) for x in sys.argv[1:7]]
R = float(sys.argv[7])
ux = a ** .5; vx = m / ux; vy = (b - m * m / a) ** .5
B = np.array([[ux, vx, s1 * ux + s2 * vx], [0, vy, s2 * vy], [0, 0, H]])
vol = ux * vy * H
N = [int(R / x) + 3 for x in (ux * 0.5, vy * 0.5, H)]
g = np.meshgrid(*[np.arange(-n, n + 1) for n in N], indexing='ij')
n = np.stack([x.ravel() for x in g], 1).astype(float)


def lsum(f):
    y = (n + f) @ B.T
    q = (y * y).sum(1)
    k = (q < R * R) & (q > 1e-12)
    s3 = q[k] ** -3
    cnt = k.sum() + (1 if not np.any(q < 1e-12) else 0)
    # continuum tail from the radius containing cnt points' volume
    Re = (k.sum() * vol / (4 / 3 * np.pi)) ** (1 / 3)
    return (2 * s3 - s3 * s3).sum() + 2 * 4 * np.pi / (3 * Re ** 3 * vol)


print('S = %.8f' % lsum(np.zeros(3)))
for i in range(8, len(sys.argv) - 2, 3):
    f = np.array([float(x) for x in sys.argv[i:i + 3]])
    print('X(%s) = %.8f' % (f, lsum(f)))
