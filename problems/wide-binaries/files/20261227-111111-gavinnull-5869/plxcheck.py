# Independent re-implementation (verifier): parallax-consistency cut vs depth term.
# Model: M=1 Msun, a ~ a^-1.6 (support restricted to [8500,1e5] au; a<9000 au cannot give s>=18 kau),
# thermal e (cap 0.999), uniform mean anomaly, Haar-random orientation (QR), V ~ N(0,25 km/s) per axis.
# Usage: python plxcheck.py NPERDIST SEED
import sys
import numpy as np

GM = 1.32712440018e11          # km^3 s^-2
AU = 1.495978707e8             # km
PC = 206264.806247             # au
NRM = lambda x: x / np.linalg.norm(x, axis=1)[:, None]
dot = lambda x, y: np.einsum('ij,ij->i', x, y)


def kepler(Mn, e):
    E = Mn + 0.85 * e * np.sign(np.sin(Mn))
    for _ in range(60):
        E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    return E, np.max(np.abs(E - e * np.sin(E) - Mn))


def draw(N, dpc, rng):
    q = -0.6
    a = (8500.0**q + rng.random(N) * (1e5**q - 8500.0**q)) ** (1 / q)
    e = np.minimum(np.sqrt(rng.random(N)), 0.999)
    E, res = kepler(rng.uniform(0, 2 * np.pi, N), e)
    x = a * (np.cos(E) - e); y = a * np.sqrt(1 - e * e) * np.sin(E)
    f = np.sqrt(GM / (a * AU)) / (1 - e * np.cos(E))
    vx = -f * np.sin(E); vy = f * np.sqrt(1 - e * e) * np.cos(E)
    Q, R = np.linalg.qr(rng.standard_normal((N, 3, 3)))
    Q = Q * np.sign(np.diagonal(R, axis1=1, axis2=2))[:, None, :]   # Haar on O(3); reflection harmless
    r = Q[:, :, 0] * x[:, None] + Q[:, :, 1] * y[:, None]
    dv = Q[:, :, 0] * vx[:, None] + Q[:, :, 1] * vy[:, None]
    n1 = NRM(rng.standard_normal((N, 3)))
    V = 25.0 * rng.standard_normal((N, 3))
    d1 = dpc * PC
    p2 = d1 * n1 + r
    d2 = np.linalg.norm(p2, axis=1); n2 = p2 / d2[:, None]
    ang = np.arctan2(np.linalg.norm(np.cross(n1, n2), axis=1), dot(n1, n2))
    s = d1 * ang
    k = (s >= 18e3) & (s <= 22e3)
    return dict(s=s[k], r=r[k], dv=dv[k], n1=n1[k], n2=n2[k], V=V[k], d2=d2[k], d1=d1,
                z=dot(r[k], n1[k]), res=res, ntot=N)


def analyse(D, dpc, sig, rng):
    n1, n2, V, dv, d1, d2, s = D['n1'], D['n2'], D['V'], D['dv'], D['d1'], D['d2'], D['s']
    nm = NRM(n1 + n2)
    P = lambda w: w - dot(w, nm)[:, None] * nm
    vc = np.sqrt(GM / (s * AU))
    v1 = V; v2 = V + dv
    mu1 = (v1 - dot(v1, n1)[:, None] * n1) / d1
    mu2 = (v2 - dot(v2, n2)[:, None] * n2) / d2[:, None]
    Eeq = dot(V, n1)[:, None] * n1 - dot(V, n2)[:, None] * n2            # equal-distance term (star 2 at d1*n2)
    T = d1 * ((V - dot(V, n2)[:, None] * n2) / d2[:, None] - (V - dot(V, n1)[:, None] * n1) / d1)
    Z = np.linalg.norm(P(T - Eeq), axis=1)
    out = dict(
        u_none=np.linalg.norm(P(dv), axis=1) / vc,
        u_cd=np.linalg.norm(P(d1 * (mu2 - mu1)), axis=1) / vc,
        u_vr=np.linalg.norm(P(d1 * (mu2 - mu1) - Eeq), axis=1) / vc,
        kZ=Z / vc * dpc / (s / 1e4) ** 1.5,
        zs=np.abs(D['z']) / s,
    )
    plx1 = 1000 * PC / d1; plx2 = 1000 * PC / d2
    noise = {}
    for sg in sig:
        e1 = sg * rng.standard_normal(len(s)); e2 = sg * rng.standard_normal(len(s))
        p1 = plx1 + e1; p2 = plx2 + e2
        dd1 = 1000 * PC / p1; dd2 = 1000 * PC / p2
        u_own = np.linalg.norm(P(dd2[:, None] * mu2 - dd1[:, None] * mu1), axis=1) / vc
        noise[sg] = (p1 - p2, u_own)
    return out, noise


def main():
    N = int(float(sys.argv[1])); seed = int(sys.argv[2])
    sigs = [0.01, 0.02, 0.05, 0.1]; ns = [2, 3, 6]
    print('d_pc sig n eta keep kZmed kZmed0 dkZ% uN_med uN_med0 PN PN0 Pcd Pvr Pown exc exc0 dexc% zs_med zs_med0')
    for j, dpc in enumerate([25, 50, 100, 200]):
        rng = np.random.default_rng(seed + j)
        parts = [draw(1_000_000, dpc, rng) for _ in range(N // 1_000_000)]
        D = {k: (np.concatenate([p[k] for p in parts]) if isinstance(parts[0][k], np.ndarray) and parts[0][k].ndim >= 1 else parts[0][k]) for k in parts[0]}
        res = max(p['res'] for p in parts)
        O, noise = analyse(D, dpc, sigs, rng)
        uN0 = O['u_none']; ucd = O['u_cd']
        PN0 = np.mean(uN0 > 1); exc0 = np.mean(ucd > 1) - PN0
        kZ0 = np.median(O['kZ']); zs0 = np.median(O['zs'])
        print(f'# d={dpc} pc retained {len(uN0)} of {N}; kepler maxres {res:.1e}; '
              f'P(u_none>sqrt2)={np.mean(uN0 > np.sqrt(2)):.2e}; uncut: kZmed={kZ0:.4f} uNmed={np.median(uN0):.4f} '
              f'PN={PN0:.4f} Pcd={np.mean(ucd > 1):.4f} Pvr={np.mean(O["u_vr"] > 1):.4f} zsmed={zs0:.4f}')
        for sg in sigs:
            dp, u_own = noise[sg]
            eta = 1000 * (20e3 / PC) / (dpc**2 * np.sqrt(2) * sg)
            for n in ns:
                k = np.abs(dp) < n * np.sqrt(2) * sg
                PN = np.mean(uN0[k] > 1); Pcd = np.mean(ucd[k] > 1)
                exc = Pcd - PN; kZ = np.median(O['kZ'][k])
                print(f'{dpc} {sg} {n} {eta:.3f} {k.mean():.4f} {kZ:.4f} {kZ0:.4f} {100*(kZ/kZ0-1):+.1f} '
                      f'{np.median(uN0[k]):.4f} {np.median(uN0):.4f} {PN:.4f} {PN0:.4f} {Pcd:.4f} '
                      f'{np.mean(O["u_vr"][k] > 1):.4f} {np.mean(u_own[k] > 1):.4f} {exc:.4f} {exc0:.4f} '
                      f'{100*(exc/exc0-1):+.1f} {np.median(O["zs"][k]):.4f} {zs0:.4f}')
        sys.stdout.flush()


if __name__ == '__main__':
    main()
