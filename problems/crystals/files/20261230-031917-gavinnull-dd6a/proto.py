import numpy as np, math, sys
from scipy.special import gammaincc, gamma

ALPHA = 0.2
K = 9
rng = np.arange(-K, K+1)
N = np.array(np.meshgrid(rng, rng, rng, indexing='ij')).reshape(3, -1).T
N = N[np.any(N != 0, axis=1)]
# keep half (n ~ -n)
key = N[:, 0]*10000 + N[:, 1]*100 + N[:, 2]
first = (N[:, 0] > 0) | ((N[:, 0] == 0) & (N[:, 1] > 0)) | ((N[:, 0] == 0) & (N[:, 1] == 0) & (N[:, 2] > 0))
N = N[first]
n1, n2, n3 = N[:, 0].astype(float), N[:, 1].astype(float), N[:, 2].astype(float)
P = np.stack([n2*n2, n3*n3, 2*n2*n3, 2*n1*n3, 2*n1*n2], axis=1)  # dq/dx, x=(b,c,d,e,f)
Q0 = n1*n1


def gram(x):
    b, c, d, e, f = x
    return np.array([[1, f, e], [f, b, d], [e, d, c]])


def det_derivs(x):
    b, c, d, e, f = x
    D = b*c - d*d - c*f*f - b*e*e + 2*d*e*f
    g = np.array([c - e*e, b - f*f, -2*d + 2*e*f, -2*b*e + 2*d*f, -2*c*f + 2*d*e])
    H = np.zeros((5, 5))
    H[0, 1] = H[1, 0] = 1
    H[0, 3] = H[3, 0] = -2*e
    H[1, 4] = H[4, 1] = -2*f
    H[2, 2] = -2
    H[2, 3] = H[3, 2] = 2*f
    H[2, 4] = H[4, 2] = 2*e
    H[3, 3] = -2*b
    H[3, 4] = H[4, 3] = 2*d
    H[4, 4] = -2*c
    return D, g, H


def ak(s, k, q):
    z = math.pi*ALPHA*q
    # (-1)^k Gamma(s+k,z)/(Gamma(s) q^(s+k))
    return (-1)**k * gammaincc(s+k, z)*gamma(s+k)/gamma(s)/q**(s+k)


def Fs(s, x):
    q = Q0 + P @ np.asarray(x)
    a0, a1, a2 = ak(s, 0, q), ak(s, 1, q), ak(s, 2, q)
    val = 2*a0.sum()
    gr = 2*(a1 @ P)
    He = 2*(P.T * a2) @ P
    D, gD, HD = det_derivs(x)
    C = math.pi**s*ALPHA**(s-1.5)/(gamma(s)*(s-1.5))
    w = D**-0.5
    gw = -0.5*D**-1.5*gD
    Hw = 0.75*D**-2.5*np.outer(gD, gD) - 0.5*D**-1.5*HD
    val += C*w - (math.pi*ALPHA)**s/gamma(s+1)
    gr += C*gw
    He += C*Hw
    return val, gr, He


def Rfull(x):
    u, gu, Hu = Fs(3, x)
    v, gv, Hv = Fs(6, x)
    R = u*u/v
    g = 2*u*gu/v - u*u*gv/v**2
    H = (2*np.outer(gu, gu)/v + 2*u*Hu/v - 2*u*(np.outer(gu, gv)+np.outer(gv, gu))/v**2
         - u*u*Hv/v**2 + 2*u*u*np.outer(gv, gv)/v**3)
    return R, g, H, u, v


if __name__ == '__main__':
    x0 = np.array([1, 1, .5, .5, .5])
    R, g, H, u, v = Rfull(x0)
    print('FCC E3, E6, R', u, v, R, 'E', -R/2)
    print('grad', g)
    print('eig H', np.linalg.eigvalsh(H))
    # finite-difference check
    eps = 1e-5
    for a in range(5):
        dx = np.zeros(5); dx[a] = eps
        print(a, (Rfull(x0+dx)[0]-Rfull(x0-dx)[0])/(2*eps), g[a])
    xt = np.array([1.2, 1.5, 0.3, 0.2, 0.4])
    R1, g1, H1, _, _ = Rfull(xt)
    for a in range(5):
        dx = np.zeros(5); dx[a] = eps
        print('gchk', (Rfull(xt+dx)[0]-Rfull(xt-dx)[0])/(2*eps), g1[a],
              ((Rfull(xt+dx)[1]-Rfull(xt-dx)[1])/(2*eps) - H1[a]).max())
    # alpha independence check
    for al in (0.15, 0.25):
        ALPHA = al
        print('alpha', al, Rfull(xt)[0], Rfull(x0)[0])
