"""Float layer sums for 3-atom cells in Bai coordinates (numerical only).

G = (a, b, m, h1, h2, h3), shifts p1, p2, p3 in fractional coordinates of
P = Z u + Z v, u = (sqrt a, 0), v = (m/sqrt a, sqrt(b - m^2/a)).
-2E = C0 + (2/3) sum_i sum_{n>=1} C(sigma_{i,n}, eta_{i,n}),
C(z, L) = sum_{y in P} w(|z - y|^2 + L^2), w(s) = 2 s^-3 - s^-6.
In-plane tail: continuum beyond the radius R_eff with pi R_eff^2 / A equal to
the number of points summed directly; vertical tail: continuum from half a mean
layer spacing beyond the last explicit layer.
"""
import numpy as np

RC = 12.0


def basis(a, b, m):
    ux = np.sqrt(a)
    vx = m / ux
    vy = np.sqrt(b - m * m / a)
    return ux, vx, vy


class Layer:
    def __init__(self, a, b, m, rc=None):
        rc = RC if rc is None else rc
        self.a, self.b, self.m = a, b, m
        ux, vx, vy = basis(a, b, m)
        self.ux, self.vx, self.vy = ux, vx, vy
        self.A = ux * vy
        n = int(rc / min(np.sqrt(a), vy)) + 3
        I, J = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1), indexing='ij')
        X = (I * ux + J * vx).ravel()
        Y = (J * vy).ravel()
        q = X * X + Y * Y
        keep = q < (rc + 3) ** 2
        self.X, self.Y = X[keep], Y[keep]
        self.rc = rc

    def cart(self, z):
        z = np.asarray(z, float)
        return z[..., 0] * self.ux + z[..., 1] * self.vx, z[..., 1] * self.vy

    def C(self, z, L, retmin=False):
        cx, cy = self.cart(z)
        cx = np.asarray(cx)[..., None]
        cy = np.asarray(cy)[..., None]
        dx = cx - self.X
        dy = cy - self.Y
        q = dx * dx + dy * dy
        mask = q < self.rc ** 2
        s = q + L * L
        s3 = s ** -3
        val = np.where(mask, 2 * s3 - s3 * s3, 0.0).sum(-1)
        R2 = mask.sum(-1) * self.A / np.pi
        val = val + np.pi / (self.A * (R2 + L * L) ** 2)
        if retmin:
            return val, np.where(mask, s, np.inf).min(-1)
        return val

    def C0(self):
        q = self.X ** 2 + self.Y ** 2
        mask = (q > 1e-12) & (q < self.rc ** 2)
        s3 = q[mask] ** -3
        R2 = (mask.sum() + 1) * self.A / np.pi
        return (2 * s3 - s3 * s3).sum() + np.pi / (self.A * R2 * R2)


def true_m2E(G, P, hmax=10.0, lay=None):
    a, b, m, h1, h2, h3 = G
    if lay is None:
        lay = Layer(a, b, m)
    h = [h1, h2, h3]
    p = [np.asarray(x, float) for x in P]
    H = sum(h)
    tot = lay.C0()
    nmax = int(hmax / H * 3) + 3
    for i in range(3):
        sig = np.zeros(2)
        eta = 0.0
        for n in range(1, nmax + 1):
            j = (i + n - 1) % 3
            sig = sig + p[j]
            eta = eta + h[j]
            tot += (2.0 / 3.0) * lay.C(sig % 1.0, eta)
        tot += (2.0 / 3.0) * np.pi / (lay.A * H * (eta + H / 6) ** 3)
    return tot


def fcc110(d):
    a = d * d
    return (a, 2 * a, 0.0, d / 2, d / 2, d / 2), [(0.5, 0.5)] * 3


if __name__ == '__main__':
    import sys
    d = 0.971234
    G, P = fcc110(d)
    for rc in (9.0, 12.0, 16.0, 24.0):
        for hm in (8.0, 12.0, 20.0):
            lay = Layer(*G[:3], rc=rc)
            print('rc=%4.1f hmax=%4.1f  -2E = %.8f' % (rc, hm, true_m2E(G, P, hmax=hm, lay=lay)))
    print('reference 2*8.610200157 = %.8f' % (2 * 8.610200157))
