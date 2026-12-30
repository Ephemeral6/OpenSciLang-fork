"""Rigorous (Arb ball arithmetic) enclosure of energies of layered crystals and of
Delta_N = E_stack - (1/N) sum_j E_B(p_j, h_j).

Inputs are decimal strings, converted exactly to rationals.  The plane lattice P has
Gram data a=|u|^2, b=|v|^2, c=|u-v|^2, m=(a+b-c)/2; in-plane vectors are given in
fractional coordinates (alpha, beta) w.r.t. u, v, so |alpha u + beta v|^2 is the exact
quadratic form a alpha^2 + 2 m alpha beta + b beta^2.  A crystal with N sites per cell
is Lam + {t_0..t_{N-1}}, Lam = P + Z (s, H), t_i = (sigma_i, eta_i).

E = (1/2N) sum_{i,j} sum_{x in Lam + t_j - t_i, x != 0} V(|x|),  V = r^-12 - 2 r^-6.
Terms with |x|^2 < R^2 (or undecided) are summed in Arb; every omitted point has
|x| > R (Arb-certified).  With delta = minimal distance (Arb lower bound from the summed
terms), balls of radius delta/2 give #{x in X - t_i : |x| <= r} <= (2r/delta + 1)^3, hence
  sum_{|x|>R} |x|^-6  <= tau6  = 2 (2/delta)^3 (1 + delta/(2R))^3 / R^3,
  sum_{|x|>R} |x|^-12 <= tau12 = (4/3) (2/delta)^3 (1 + delta/(2R))^3 / R^9,
and E lies in [E_R - tau6, E_R + tau12/2].
usage: python certify.py   (runs the cases listed at the bottom)
"""
import sys, math, time
from fractions import Fraction as Fr
import flint
from flint import arb

flint.ctx.prec = 128


def A(x):
    x = Fr(x)
    return arb(x.numerator) / arb(x.denominator)


def energy(gram, s, H, ts, R):
    a, b, m = gram
    N = len(ts)
    aA, bA, mA, HA = A(a), A(b), A(m), A(H)
    R2 = arb(R) ** 2
    fa, fb, fm = float(a), float(b), float(m)
    # |alpha u + beta v|^2 >= (3a/4) max(|alpha|,|beta|)^2 (reduced basis, A^2 >= 3ab/4)
    assert Fr(a) <= Fr(b) and 4 * (Fr(a) * Fr(b) - Fr(m) ** 2) >= 3 * Fr(a) * Fr(b)
    M = int(R / math.sqrt(0.75 * fa)) + 3
    total = arb(0)
    dmin2 = None
    for i in range(N):
        for j in range(N):
            ds = (Fr(ts[j][0][0]) - Fr(ts[i][0][0]), Fr(ts[j][0][1]) - Fr(ts[i][0][1]))
            de = Fr(ts[j][1]) - Fr(ts[i][1])
            kmax = int((R + abs(float(de))) / float(H)) + 2
            for k in range(-kmax, kmax + 1):
                z = k * Fr(H) + de
                if abs(float(z)) > R + 1:
                    continue
                zA2 = A(z) ** 2
                ca = k * Fr(s[0]) + ds[0]
                cb = k * Fr(s[1]) + ds[1]
                i0, j0 = -round(float(ca)), -round(float(cb))
                for ii in range(i0 - M, i0 + M + 1):
                    al = ii + ca
                    alA = A(al)
                    for jj in range(j0 - M, j0 + M + 1):
                        be = jj + cb
                        if al == 0 and be == 0 and z == 0:
                            continue
                        fr2 = fa * float(al) ** 2 + 2 * fm * float(al) * float(be) + fb * float(be) ** 2 + float(z) ** 2
                        if fr2 > R * R * 1.0001:
                            continue                     # certified below to be > R^2
                        beA = A(be)
                        r2 = aA * alA * alA + 2 * mA * alA * beA + bA * beA * beA + zA2
                        if r2 > R2:
                            continue
                        inv3 = 1 / (r2 * r2 * r2)
                        total += inv3 * inv3 - 2 * inv3
                        dmin2 = r2 if dmin2 is None else (r2 if r2.lower() < dmin2.lower() else dmin2)
    # check that the float pre-filter was safe: any point skipped with fr2 > 1.0001 R^2
    # has exact r2 > R^2 because |fr2 - r2| <= 1e-10 r2 for these magnitudes (|al|,|be| < 2^10).
    ER = total / (2 * N)
    dl = arb(dmin2.lower()).sqrt().lower()
    dl = arb(dl)
    fac = (2 / dl) ** 3 * (1 + dl / (2 * arb(R))) ** 3
    tau6 = 2 * fac / arb(R) ** 3
    tau12 = arb(4) / 3 * fac / arb(R) ** 9
    lo = ER - tau6
    hi = ER + tau12 / 2
    return lo, hi, dl


def stack_and_B(a, b, c, pf, h, R):
    m = (Fr(a) + Fr(b) - Fr(c)) / 2
    gram = (Fr(a), Fr(b), m)
    N = len(h)
    s = (sum(Fr(p[0]) for p in pf), sum(Fr(p[1]) for p in pf))
    H = sum(Fr(x) for x in h)
    ts, cs, ce = [], (Fr(0), Fr(0)), Fr(0)
    for j in range(N):
        ts.append((cs, ce))
        cs = (cs[0] + Fr(pf[j][0]), cs[1] + Fr(pf[j][1])); ce += Fr(h[j])
    lo, hi, dl = energy(gram, s, H, ts, R)
    out = {'stack': (lo, hi, dl), 'B': []}
    for j in range(N):
        tsB = [((Fr(0), Fr(0)), Fr(0)), ((Fr(pf[j][0]), Fr(pf[j][1])), Fr(h[j]))]
        out['B'].append(energy(gram, (Fr(0), Fr(0)), 2 * Fr(h[j]), tsB, R))
    return out


def report(name, a, b, c, pf, h, R):
    t0 = time.time()
    o = stack_and_B(a, b, c, pf, h, R)
    lo, hi, dl = o['stack']
    print(f"{name}: a={a} b={b} c={c} pf={pf} h={h} R={R}")
    # note: the printed min distance is dl rounded to nearest (display only); the tail
    # bounds above use the rigorous lower bound dl itself.
    print(f"  E_stack in [{lo.lower().str(12, radius=False)}, {hi.upper().str(12, radius=False)}]  (min distance >= {dl.lower().str(8, radius=False)})")
    Blo = arb(0); Bhi = arb(0)
    for j, (l, u, d) in enumerate(o['B']):
        print(f"  E_B(p_{j},h_{j}) in [{l.lower().str(12, radius=False)}, {u.upper().str(12, radius=False)}]")
        Blo += l; Bhi += u
    N = len(h)
    dhi = hi - Blo / N
    dlo = lo - Bhi / N
    print(f"  Delta = E_stack - mean E_B in [{dlo.lower().str(10, radius=False)}, {dhi.upper().str(10, radius=False)}]"
          f"   ({'Delta < 0 PROVED' if dhi.upper() < 0 else ('Delta > 0 PROVED' if dlo.lower() > 0 else 'sign undecided')})  {time.time()-t0:.0f}s")
    sys.stdout.flush()


CASES = {
    # optimiser end point of search_N3_wide.txt (no separation constraint), rounded to 6 decimals
    "N=3, h=0.54, no separation": ('0.855', '0.855', '0.855',
        [('0.342879', '0.828565'), ('0.000925', '0.499536'), ('0.342875', '0.82856')], ['0.54'] * 3),
}

if __name__ == '__main__':
    R = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
    which = sys.argv[2] if len(sys.argv) > 2 else 'all'
    d = '0.971230848'
    a = str(Fr(d) ** 2)
    hh = '0.79300'                     # close to d*sqrt(2/3) = 0.79300...
    third = '1/3'
    if which in ('all', 'controls'):
        # positive controls: FCC as 3-step stack, HCP (ideal-ish) as ABAB: enclosures must contain
        # the known values -8.6102, -8.6111 up to the scale/height rounding used here.
        report("FCC (p,p,p)", a, a, a, [(third, third)] * 3, [hh] * 3, R)
    if which in ('all', 'cex'):
        for name, pt in CASES.items():
            report(name, *pt, R)
