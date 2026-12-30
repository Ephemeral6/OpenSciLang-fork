"""Float controls (not part of the proof): centre values of lat.py against a plain
direct lattice sum with a large cutoff plus an integral tail, and single-box bounds
around FCC for several half-widths."""
import itertools
import numpy as np
import lat

PTS = {
    'FCC (60 deg basis)': [1, 1, 0.5, 0.5, 0.5],
    'FCC (1,1,0,1/2,1/2)': [1, 1, 0, 0.5, 0.5],
    'BCC': [1, 1, -1/3, 1/3, 1/3],
    'SC': [1, 1, 0, 0, 0],
    'rand A': [1.3, 2.1, 0.4, 0.2, 0.35],
    'rand B': [2.5, 5.0, -0.9, 0.3, 0.1],
}


def direct(x, rc=40.0):
    b, c, d, e, f = x
    G = np.array([[1, f, e], [f, b, d], [e, d, c]], float)
    L = np.linalg.cholesky(G).T            # columns: basis vectors with Gram G
    lam = np.linalg.eigvalsh(G)[0]
    K = int(np.ceil(rc / np.sqrt(lam)))
    r = np.arange(-K, K + 1)
    E3 = E6 = 0.0
    for n1 in r:
        n = np.array(np.meshgrid([n1], r, r, indexing='ij')).reshape(3, -1).T
        q = np.einsum('ni,ij,nj->n', n, G, n)
        q = q[(q > 1e-12) & (q <= rc * rc)]
        E3 += (q ** -3.0).sum()
        E6 += (q ** -6.0).sum()
    vol = np.sqrt(np.linalg.det(G))
    E3 += 4 * np.pi / (3 * rc ** 3) / vol
    E6 += 4 * np.pi / (9 * rc ** 9) / vol
    return E3 * E3 / E6


def main():
    print('point                    lat.py -Rt(c)/2     direct -R/2    (box half-width 2^-20)')
    for k, x in PTS.items():
        xc = np.array([x], float)
        # BCC has -1/3: round to the 2^-30 grid used by the B&B
        xc = np.round(xc * 2 ** 30) / 2 ** 30
        r = lat.box_bound(xc, np.full((1, 5), 2.0 ** -20), 17.222)
        Rd = direct(xc[0])
        print('%-24s %.9f        %.9f   box bound %.9f  >= R_direct: %s' % (k, -r['Rtc'][0] / 2, -Rd / 2, r['bound'][0], r['bound'][0] >= Rd))
    print()
    x0 = np.array([[1, 1, 0.5, 0.5, 0.5]])
    for j in range(8, 14):
        r = lat.box_bound(x0, np.full((1, 5), 2.0 ** -j), 17.222)
        print('FCC box half-width 2^-%d: bound %.7f  (R0 %.5f, Rt(c) %.7f, negdef %s, delta3 %.2e)'
              % (j, r['bound'][0], r['R0'][0], r['Rtc'][0], r['negdef'][0], r['delta3'][0]))


if __name__ == '__main__':
    main()
