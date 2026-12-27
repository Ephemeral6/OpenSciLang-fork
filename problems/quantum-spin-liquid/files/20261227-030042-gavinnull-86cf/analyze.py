"""Merge scan outputs, list all sign changes of (E_s1 - E_t) on the full grid,
and redo the pre-registered hold-out test in exact rational arithmetic.
Usage: python analyze.py OUTDIR"""
import sys, glob, os, re
from fractions import Fraction as F

d = sys.argv[1]
pat = re.compile(r"g=([\d.]+) E0=(\S+) Es1=(\S+) Et=(\S+)")
for N in (16, 18, 20):
    files = glob.glob(os.path.join(d, f'scan_{N}.txt')) + glob.glob(os.path.join(d, f'geo_{N}*.txt'))
    rows = []
    for f in files:
        for line in open(os.path.join(d, os.path.basename(f))):
            m = pat.search(line)
            if m:
                rows.append(tuple(map(float, m.groups())))
    rows.sort()
    gs = [r[0] for r in rows]
    st = [b - a for a, b in zip(gs, gs[1:])]
    steps = f"{min(st):.1e}..{max(st):.3f}"
    ch = [(a[0], b[0]) for a, b in zip(rows, rows[1:]) if (a[2] - a[3] > 0) != (b[2] - b[3] > 0)]
    mins = min(rows, key=lambda r: abs(r[2] - r[3]))
    print(f"N={N}: {len(rows)} grid points g in [{gs[0]}, {gs[-1]}], steps {steps}; "
          f"sign changes of Es1-Et in {ch}; min |Es1-Et| on grid = {abs(mins[2]-mins[3]):.4f} at g={mins[0]}")
    # Weyl: each sorted eigenvalue of H1+gH2 restricted to S=0 or S=1 moves by at most
    # [lmin, lmax]*dg, lmax(H2)=N/2 (ferro), lmin(H2)>=-3/4*2N  => f=Es1-Et is Lipschitz with L<=2N.
    L = 2 * N
    open_iv = [(a[0], b[0]) for a, b in zip(rows, rows[1:])
               if ((a[2] - a[3] > 0) == (b[2] - b[3] > 0)) and abs(a[2] - a[3]) + abs(b[2] - b[3]) <= L * (b[0] - a[0])]
    print(f"   Lipschitz L=2N={L}: grid intervals without sign change where a hidden pair of zeros is NOT excluded: "
          f"{len(open_iv)}" + (f", spanning g in [{open_iv[0][0]}, {open_iv[-1][1]}]" if open_iv else ""))
    print(f"   {open_iv}")
    for g0 in (0.0, 0.3, 0.4, 0.5, 0.6, 0.7):
        for r in rows:
            if abs(r[0] - g0) < 1e-9:
                print(f"   g={g0}: E0/N={r[1]/N:.8f}")

g = {16: F('0.4078012575'), 18: F('0.5007296873'), 20: F('0.4923437879')}
total = abs(g[20] - g[16])
thr = total / 2
print(f"total change 16->20 = {float(total):.6f}, threshold = {float(thr):.6f}")
for name, p in (('A 1/N', F(1)), ('B 1/N^1.5', F(3, 2))):
    # exact for A; for B use x = N^-1.5 as float->Fraction (irrational)
    x = {N: (F(1, N) if p == 1 else F(N ** -1.5)) for N in g}
    a = (g[16] - g[18]) / (x[16] - x[18])
    ginf = g[16] - a * x[16]
    pred = ginf + a * x[20]
    err = pred - g[20]
    print(f"{name}: g_inf={float(ginf):.4f} a={float(a):.3f} pred20={float(pred):.4f} err={float(err):+.4f} "
          f"|err|/thr={float(abs(err)/thr):.2f}")
x16, x20 = F(1, 16), F(1, 20)
a = (g[16] - g[20]) / (x16 - x20)
print(f"two-point 1/N line through 16,20: g_inf={float(g[16] - a * x16):.4f}")
