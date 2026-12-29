"""Float post-processing (not proof): subtract margins from SDP minorants, write rational family,
report float min of lambda_min(D(k))/g(k).  Usage: python shrink2d.py search.json fam.json [relmargin]"""
import sys, json, math
from fractions import Fraction
import numpy as np
from common2d import *

src = json.load(open(sys.argv[1])); out = sys.argv[2]
rel = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
delta = src["delta"]; rho = 2 * delta * A; RF = src["RF"]; Rfree = src["Rfree"]

def fgrid(N, ns=200, nt=1441):
    r = A * math.sqrt(N); q = r * r
    S, T = np.meshgrid(np.linspace(0, rho, ns), np.linspace(0, 2 * math.pi, nt))
    S = S.ravel(); T = T.ravel()
    y = q + 2 * S * r * np.cos(T) + S * S
    Kv = np.array([K(q, yy) for yy in y])
    return T, wp(q) + Kv * (2 * r * np.cos(T) + S) ** 2

fam = []
for o in src["orbits"]:
    al, be, ga = o["M"]
    T, f = fgrid(o["N"])
    quad = al * np.cos(T) ** 2 + be * np.sin(T) ** 2 + 2 * ga * np.cos(T) * np.sin(T)
    viol = max(0.0, float(np.max(quad - f)))
    eta = 1.5 * viol + rel * (abs(al) + abs(be)) / 2 + 1e-6
    M = [al - eta, be - eta, ga]
    Mq = [str(Fraction(round(x * 10**12), 10**12)) for x in M]
    T, f = fgrid(o["N"], 100, 721)
    quad = M[0] * np.cos(T) ** 2 + M[1] * np.sin(T) ** 2 + 2 * M[2] * np.cos(T) * np.sin(T)
    print(f"orbit {o['rep']} N={o['N']}: sampled viol {viol:.3e}, eta {eta:.3e}, min slack after {np.min(f - quad):.3e}")
    fam.append({"rep": o["rep"], "N": o["N"], "M": Mq})

json.dump({"a": f"{A_NUM}/{A_DEN}", "delta": str(Fraction(delta).limit_denominator(1000)),
           "Rfree": Rfree, "RF": RF, "orbits": fam}, open(out, "w"), indent=1)

# float Bloch scan over the whole disc |k|<=|K|
def analytic_M(X):
    r = np.linalg.norm(X); q = r * r; eps = rho / (2 * r)
    Klo = K(q, (r - rho) ** 2)
    return (wp(q) + Klo * (1 + 1 / eps) * rho ** 2) * np.eye(2) + 4 * Klo * (1 + eps) * np.outer(X, X)

Ms = []
freeN = {o["N"]: o for o in fam}
for (rep, N, orb) in orbits(RF):
    if N in freeN and freeN[N]["rep"] == list(rep):
        al, be, ga = [float(Fraction(x)) for x in freeN[N]["M"]]
        for mn in orb:
            g = next(g for g in group() if act(g, rep) == mn)
            sgn = -1.0 if g[1] else 1.0
            X = vec(*mn); e = X / np.linalg.norm(X); p = np.array([-e[1], e[0]])
            Ms.append((X, al * np.outer(e, e) + be * np.outer(p, p) + sgn * ga * (np.outer(e, p) + np.outer(p, e))))
    else:
        assert A * math.sqrt(N) > Rfree
        for mn in orb:
            Ms.append((vec(*mn), analytic_M(vec(*mn))))
nn = [vec(*mn) for mn in [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]]
Xs = np.array([X for X, M in Ms]); Mm = np.array([M for X, M in Ms]); NNa = np.array(nn)
tmax = 4 * math.pi / (3 * A)
worst = (9, None)
for th in np.linspace(0, 2 * math.pi, 721):
    nv = np.array([math.cos(th), math.sin(th)])
    z = Xs @ nv; zn = NNa @ nv
    for t in np.concatenate([[1e-4], np.linspace(0.01, tmax, 300)]):
        h = (1 - np.cos(t * z)) / t ** 2; hn = (1 - np.cos(t * zn)) / t ** 2
        D = np.einsum("i,ijk->jk", h, Mm)
        lam = np.linalg.eigvalsh(D)[0] / hn.sum()
        if lam < worst[0]:
            worst = (lam, (t, th))
print(f"float min lambda_min(D)/g over disc: {worst[0]:.5f} at t={worst[1][0]:.4f}, theta={math.degrees(worst[1][1]):.2f} deg")
