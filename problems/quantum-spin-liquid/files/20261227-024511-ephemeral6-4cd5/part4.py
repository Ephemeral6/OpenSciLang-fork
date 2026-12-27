"""Part 4: model-level error injections. Each mutated model should move at least one root out of the
reviewed intervals (detected); unaffected roots are listed for information."""
import numpy as np
from scipy.optimize import brentq
import model as m
from part2 import TABLE, BRACKET

M0, _ = m.matrices()
Mdrop, Bdrop = m.matrices(drop=(0, 15))
print("dropped-bond model counts:", {k: len(v) for k, v in Bdrop.items()})


def make_F(M, cmode="gb", swap=False):
    def Ff(x, kind):
        g, a, b = {"g0": (x, 0, 0), "g_b": (x, 0, 0.02), "g_a": (x, 0.02, 0), "b0": (0.5, 0, x), "a0": (0.55, x, 0), "t0": (0.5, x, x)}[kind]
        if swap:
            a, b = b, a
        c = g * b if cmode == "gb" else b
        w, _ = m.low(M, g, a, b, +1, k=3, c=c); u, _ = m.low(M, g, a, b, -1, k=2, c=c)
        return w[1] - u[0]
    return Ff


for name, Ff in [("少计跨边对角键 (0,15)", make_F(Mdrop)), ("跨边对角系数写成 b 而非 g·b", make_F(M0, cmode="b")), ("交换 a、b 的角色", make_F(M0, swap=True))]:
    print("==", name)
    out = 0
    for kind, lab, lo, hi, exp in TABLE:
        lo_, hi_ = BRACKET[kind]
        flo, fhi = Ff(lo_, kind), Ff(hi_, kind)
        if flo * fhi > 0:
            print(f"   {lab}: no sign change on bracket (F={flo:+.4e},{fhi:+.4e}) -> outside interval")
            out += 1
            continue
        r = brentq(Ff, lo_, hi_, args=(kind,), xtol=1e-15)
        inside = float(lo) < r < float(hi)
        out += not inside
        print(f"   {lab}: root={r:.13f} {'inside' if inside else 'OUTSIDE'} ({lo},{hi})")
    print("   ->", "detected" if out else "NOT detected", f"({out} of 6 roots moved out)")
