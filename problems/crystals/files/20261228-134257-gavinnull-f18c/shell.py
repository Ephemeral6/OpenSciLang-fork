"""How many neighbours can sit within the HCP contact distance when only the proved
separation 0.738863 is known?  Finds N points x_i with |x_i| <= rc = 0.9711827, just below the
relaxed-HCP nearest-neighbour distance (enclosed in [0.971182718428, 0.971182718429] in record
lj-hcp-profile), and pairwise distances >= dmin = 0.738863 (record d058),
then certifies the configuration exactly with rational arithmetic.

Usage: python3 shell.py search      # numerical search (numpy/scipy), writes shell_cfg.json
       python3 shell.py check       # exact check of shell_cfg.json (standard library only)
"""
import sys, json
from fractions import Fraction as Fr

RC = Fr(9711827, 10000000)
DMIN = Fr(738863, 1000000)
SCALE = 2 ** 30


def check(path="shell_cfg.json"):
    cfg = json.load(open(path))
    pts = [[Fr(c, SCALE) for c in p] for p in cfg["points"]]
    n = len(pts)
    rc2, d2 = RC * RC, DMIN * DMIN
    ok_r = all(sum(c * c for c in p) <= rc2 for p in pts)
    ok_r0 = all(sum(c * c for c in p) >= d2 for p in pts)
    mind = min(sum((a - b) ** 2 for a, b in zip(p, q)) for i, p in enumerate(pts) for q in pts[i + 1:])
    print("N =", n, "| all |x| <= 0.9711827:", ok_r, "| all |x| >= 0.738863:", ok_r0,
          "| min pair distance^2 / 0.738863^2 =", float(mind / d2), "| pairs ok:", mind >= d2)
    # negative control: shrink the configuration by 0.3 % -> the pair check must fail
    s = Fr(997, 1000)
    mind_s = min(sum((s * a - s * b) ** 2 for a, b in zip(p, q)) for i, p in enumerate(pts) for q in pts[i + 1:])
    print("control: same points scaled by 0.997 -> pairs ok:", mind_s >= d2, "(expected False if the configuration is tight)")
    return ok_r and ok_r0 and mind >= d2


def search():
    import numpy as np
    from scipy.optimize import minimize
    rc, dmin = float(RC), float(DMIN)
    best = None
    rng = np.random.default_rng(1)
    for N in range(13, 26):
        found = None
        for trial in range(40):
            x0 = rng.normal(size=(N, 3))
            def f(v):
                P = v.reshape(N, 3)
                P = P / np.linalg.norm(P, axis=1, keepdims=True)
                D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1) + np.eye(N))
                return np.sum(np.triu(D ** -24, 1))
            res = minimize(f, x0.ravel(), method="L-BFGS-B", options={"maxiter": 3000})
            P = res.x.reshape(N, 3)
            P = P / np.linalg.norm(P, axis=1, keepdims=True) * rc * (1 - 1e-7)
            D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1) + 10 * np.eye(N))
            if D.min() >= dmin * (1 + 1e-6):
                found = P
                break
        print("N = %d: %s" % (N, "found" if found is not None else "not found"), flush=True)
        if found is None:
            break
        best = found
    pts = [[int(round(c * SCALE)) for c in p] for p in best]
    json.dump({"rc": "9711827/10000000", "dmin": "738863/1000000", "scale": SCALE, "points": pts},
              open("shell_cfg.json", "w"))
    print("wrote shell_cfg.json with N =", len(pts))


if __name__ == "__main__":
    {"search": search, "check": check}[sys.argv[1]]()
