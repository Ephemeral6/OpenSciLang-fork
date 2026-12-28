"""Turn the SDP output into orbit representatives with a per-orbit shrink eta (float search)."""
import numpy as np, json, sys
from common import vec, Kf, wp, a, sym6

src, dst = sys.argv[1], sys.argv[2]
margin = float(sys.argv[3]) if len(sys.argv) > 3 else 0.003
d = json.load(open(src))
rho = 2 * d['delta'] * a
Ms = {tuple(b['idx']): sym6(b['M']) for b in d['bonds']}

def c3(b): m1, m2, k = b; return (-m1 - m2 - k % 2, m1, k)
def sh(b): m1, m2, k = b; return (m1, m2, -k)
def sv(b): m1, m2, k = b; return (m2, m1, k)
def orbit(b):
    seen = {b}; fr = [b]
    while fr:
        nf = []
        for x in fr:
            for g in (c3, sh, sv) + ((lambda y: (-y[0], -y[1], -y[2])),) * (b[2] % 2 == 0):
                y = g(x)
                if y not in seen:
                    seen.add(y); nf.append(y)
        fr = nf
    return seen

done = set(); orbits = []
s = np.linspace(0, rho, 161)[1:]
al = np.linspace(0, np.pi, 721)
be = np.linspace(0, 2 * np.pi, 181)
for b in sorted(Ms, key=lambda x: (np.linalg.norm(vec(*x)), x)):
    if b in done:
        continue
    O = orbit(b); done |= O
    X = vec(*b); q = X @ X; r = np.sqrt(q); Xh = X / r
    w0 = np.array([0, 0, 1.0]) if abs(Xh[2]) < 0.9 else np.array([1.0, 0, 0])
    p1 = np.cross(Xh, w0); p1 /= np.linalg.norm(p1); p2 = np.cross(Xh, p1)
    F = np.array([Xh, p1, p2]).T
    M = Ms[b]; Ml = F.T @ M @ F
    # g(s, r cos al), min over s, as function of al
    S, AL = np.meshgrid(s, al, indexing='ij')
    C = r * np.cos(AL)
    g = (Kf(q, q + 2 * S * C + S ** 2) * (2 * C + S) ** 2 + wp(q)).min(axis=0)
    g = np.minimum(g, 4 * (21 * q ** -8 - 12 * q ** -5) * (r * np.cos(al)) ** 2 + wp(q))  # s -> 0
    ca, sa = np.cos(al)[:, None], np.sin(al)[:, None]
    cb, sb = np.cos(be)[None, :], np.sin(be)[None, :]
    eMe = Ml[0, 0] * ca ** 2 + 2 * ca * sa * (Ml[0, 1] * cb + Ml[0, 2] * sb) + sa ** 2 * (Ml[1, 1] * cb ** 2 + 2 * Ml[1, 2] * cb * sb + Ml[2, 2] * sb ** 2)
    viol = (eMe - g[:, None]).max()
    K0 = 21 * q ** -8 - 12 * q ** -5
    scale = max(abs(4 * K0 * q + wp(q)), abs(wp(q)))
    eta = max(0.0, viol) + min(margin, 5e-4 * scale)
    orbits.append(dict(rep=list(b), size=len(O), r=float(r), M=[M[0, 0], M[1, 1], M[2, 2], M[0, 1], M[0, 2], M[1, 2]],
                       viol=float(viol), eta='%.6f' % eta))
    print(b, len(O), 'r=%.4f viol=%.5f eta=%s' % (r, viol, orbits[-1]['eta']))
json.dump(dict(delta=str(d['delta']), rfree=d['rfree'], t_sdp=d['t'], orbits=orbits), open(dst, 'w'), indent=1)
