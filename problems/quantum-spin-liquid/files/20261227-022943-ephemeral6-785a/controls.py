"""Bond counts, positive controls against Schulz-Ziman-Poilblanc Tables II/III,
strong-coupling limit, and error-injection negative controls."""
import numpy as np
from decimal import Decimal, ROUND_HALF_EVEN
import ed

st, idx = ed.basis(8)
nnP, ddP = ed.bonds(True)
nnO, ddO = ed.bonds(False)
print("torus bonds", len(nnP), len(set(nnP)), len(ddP), len(set(ddP)))
print("open  bonds", len(nnO), len(set(nnO)), len(ddO), len(set(ddO)))
a, b = ed.bonds_by_distance(True)
print("torus generators agree:", sorted(nnP) == a, sorted(ddP) == b)
a, b = ed.bonds_by_distance(False)
print("open generators agree:", sorted(nnO) == a, sorted(ddO) == b)

H1 = ed.bond_matrix(st, idx, nnP)
H2 = ed.bond_matrix(st, idx, ddP)
pair = {p: ed.bond_matrix(st, idx, [p]) for p in ed.allpairs()}


def corr(v):
    C = np.full((ed.N, ed.N), 0.75)
    for (i, j), M in pair.items():
        C[i, j] = C[j, i] = v @ (M @ v)
    return C


def SQ(C, qx, qy):
    r = np.array([[i % 4, i // 4] for i in range(16)])
    ph = np.exp(1j * (qx * r[:, 0] + qy * r[:, 1]))
    return float(np.real(np.conj(ph) @ C @ ph)) / 16


def rnd(x, ndig):
    q = Decimal(1).scaleb(-ndig)
    return Decimal(repr(float(x))).quantize(q, rounding=ROUND_HALF_EVEN)


# Schulz et al. Table II (N=16 column) and Table III (N=16 columns), as printed
T2 = {-1.00: "-1.16457", -0.50: "-0.927249", 0.00: "-0.701780", 0.10: "-0.659817",
      0.20: "-0.619874", 0.30: "-0.582984", 0.40: "-0.551147", 0.50: "-0.528620",
      0.55: "-0.523594", 0.60: "-0.525896", 0.65: "-0.539382", 0.70: "-0.563858",
      0.80: "-0.627335", 0.90: "-0.696866", 1.00: "-0.768468", 1.20: "-0.914286",
      1.50: "-1.13578", 2.00: "-1.50771"}
T3 = {-1.00: ("0.26924", "0.02778"), -0.50: ("0.26297", "0.02780"), 0.00: ("0.24580", "0.02789"),
      0.10: ("0.23853", "0.02798"), 0.20: ("0.22811", "0.02818"), 0.30: ("0.21212", "0.02868"),
      0.40: ("0.18589", "0.03031"), 0.50: ("0.14236", "0.03709"), 0.55: ("0.11276", "0.04771"),
      0.60: ("0.07819", "0.07154"), 0.65: ("0.04290", "0.10897"), 0.70: ("0.02092", "0.13598"),
      0.80: ("0.00721", "0.15407"), 0.90: ("0.00374", "0.15930"), 1.00: ("0.00236", "0.16164"),
      1.20: ("0.00126", "0.16379"), 1.50: ("0.00067", "0.16507"), 2.00: ("0.00033", "0.16586")}

print("\n# positive control vs Schulz et al. Tables II, III (N=16)")
print("g  E0/16  printed  rounded  diff_in_last_digit | Mpp printed rounded | Mp0 printed rounded")
bad = 0
for g, s in T2.items():
    w, v = ed.lowest(H1 + g * H2, 2)
    e = w[0] / 16
    nd = len(s.split(".")[1])
    r = rnd(e, nd)
    dlast = (Decimal(s) - Decimal(repr(float(e)))) / Decimal(1).scaleb(-nd)
    C = corr(v[:, 0])
    mpp = SQ(C, np.pi, np.pi) / 18
    mp0 = SQ(C, np.pi, 0) / 18
    p1, p2 = T3[g]
    r1, r2 = rnd(mpp, 5), rnd(mp0, 5)
    ok = (str(r) == s) and (str(r1) == p1) and (str(r2) == p2)
    bad += (abs(dlast) > 1) or (abs(Decimal(p1) - Decimal(repr(float(mpp)))) > Decimal("1e-5")) or (abs(Decimal(p2) - Decimal(repr(float(mp0)))) > Decimal("1e-5"))
    print(f"{g:5.2f} {e:.12f} {s:>10} {str(r):>10} {float(dlast):+.4f} | {p1} {r1} | {p2} {r2} {'exact' if ok else 'ROUNDING-DIFF'}  gap={w[1]-w[0]:.6f}")
print("entries off by more than one last digit:", bad)

print("\n# strong coupling u=1 (H2 only)")
w, _ = ed.lowest(H2, 3)
print("E0, E1-E0:", w[0], w[1] - w[0])

print("\n# negative controls")
w0 = ed.lowest(H1, 1)[0][0]
print("g=0 torus E0 = %.14f" % w0)
for extra in [(0, 1), (0, 4)]:
    for g in (0.0, 0.5, 0.55):
        Hd = ed.bond_matrix(st, idx, nnP + [extra]) + g * H2
        E = ed.lowest(Hd, 1)[0][0]
        E0 = ed.lowest(H1 + g * H2, 1)[0][0]
        print(f"duplicate bond {extra}, g={g}: bonds={len(nnP)+1}, unique={len(set(nnP+[extra]))}, E0={E:.12f}, original={E0:.12f}, change={E-E0:+.12f}")
# wrong boundary: forgetting the mod-L reduction is equivalent to the open lattice
nnW, _ = ed.bonds(True, wrap=False)
print("no-wrap injection: bonds", len(nnW), " E0(g=0) =", ed.lowest(ed.bond_matrix(st, idx, nnW), 1)[0][0])
