"""float numerics: Hessian of -2E (f = g fixed) w.r.t. p=(ux,vx,vy,s1,s2,H) at a few lattices."""
import numpy as np, itertools, sys
R = 7.0
def e2(p, f1, f2):
    ux, vx, vy, s1, s2, H = p
    B = np.array([[ux, vx, s1 * ux + s2 * vx], [0, vy, s2 * vy], [0, 0, H]])
    N = 12
    n = np.array(list(itertools.product(range(-N, N + 1), repeat=3)), float)
    lat = n @ B.T
    vol = ux * vy * H
    def X(f, self=False):
        y = lat + B @ f
        q = (y * y).sum(1)
        m = q < R * R
        if self: m &= q > 1e-12
        q = q[m]
        return (2 / q ** 3 - 1 / q ** 6).sum() + 8 * np.pi / (3 * R ** 3 * vol)
    f3 = -np.array(f1) - np.array(f2)
    return X(np.zeros(3), True) + (2 / 3) * (X(np.array(f1)) + X(np.array(f2)) + X(f3))
d = 0.971230848
pF = np.array([d, 0, 2 ** .5 * d, 0.5, 0.5, 1.5 * d])
g = [1 / 3] * 3
pts = {'LF': pF, 'far': np.array([1.0, 0.2, 1.4, 0.3, 0.3, 1.6])}
h = 1e-2
for name, p0 in pts.items():
    Hm = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            ei = np.eye(6)[i] * h; ej = np.eye(6)[j] * h
            Hm[i, j] = (e2(p0 + ei + ej, g, g) - e2(p0 + ei - ej, g, g) - e2(p0 - ei + ej, g, g) + e2(p0 - ei - ej, g, g)) / (4 * h * h)
    print(name, 'val', e2(p0, g, g))
    np.set_printoptions(precision=1, suppress=True, linewidth=150)
    print(Hm)
    print('eig', np.linalg.eigvalsh(Hm))
