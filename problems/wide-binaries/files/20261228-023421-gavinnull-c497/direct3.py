"""Direct simulation (no re-weighting): draw a from dN/dlog a ~ a^(gamma+1) phi(a/a2), a2 = 1, then count
u > 1.2 among systems whose s falls within +-0.01 dex of x.  Re-uses the orbit generator of u_mc2.py.
Usage: python direct3.py SEED out.txt
"""
import sys
import numpy as np
from u_mc2 import sample

CASES = [("sharp", -1.0, 0.3), ("exp", -1.0, 0.1), ("sharp", -1.5, 0.2), ("sharp", -1.0, 0.03)]


def draw_a(rng, n, gam, kind, x):
    lo = x / 3.0
    hi = 1.0 if kind == "sharp" else 40.0
    p = gam + 1.0
    U = rng.random(n)
    if p == 0:
        a = lo * (hi / lo) ** U
    else:
        a = (lo ** p + U * (hi ** p - lo ** p)) ** (1 / p)
    if kind == "exp":
        a = a[rng.random(n) < np.exp(-a)]
    return a


def main(seed, out):
    rng = np.random.default_rng(seed)
    lines = [f"seed={seed}"]
    for kind, gam, x in CASES:
        nin = nhi = 0
        ntot = 0
        while nin < 600000:
            a = draw_a(rng, 4_000_000, gam, kind, x)
            g, u, _, _, _ = sample(rng, a.size, 1.0)  # thermal
            s = g * a
            sel = np.abs(np.log10(s / x)) < 0.01
            nin += int(sel.sum()); nhi += int((u[sel] > 1.2).sum()); ntot += a.size
        f = nhi / nin
        lines.append(f"{kind} gamma={gam} x={x}: N_drawn={ntot} N_bin={nin} N(u>1.2)={nhi} "
                     f"frac={f:.6f} +- {np.sqrt(f*(1-f)/nin):.6f}")
        print(lines[-1], flush=True)
    open(out, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
