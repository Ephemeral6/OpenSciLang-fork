"""Certified constants for the global-to-local bridge record (crystals topic).

All quantities that enter a proof are computed with Arb balls (python-flint).
Floating point is used only for sorting and for the labelled control at the end.

a and h are balls of radius 1e-18 around the decimals below.  By lj-hcp-waves the
optimal two-parameter HCP R* (energy e*, the reference of lj-hcp-waves) has its a*, h*
inside these balls, and so does the exact decimal crystal R of #950.  Every certified
inequality below therefore holds for both.  Stacking energies are relative to HCP with
the same layers, i.e. relative to e* when the layers are those of R*.
V(r) = r^-12 - 2 r^-6, every pair counted once.

Usage:  python3 bridge.py            (prints everything; about 10 s)
        python3 bridge.py json DIR   (writes stacking JSON files for crystal.py)
"""
import sys
from math import gcd
from flint import arb, ctx

ctx.prec = 256

A_DEC = "0.971273859360120079"
H_DEC = "0.792930158304216437"
a = arb(A_DEC, "1e-18")
h = arb(H_DEC, "1e-18")
TOL = arb("1e-12")      # slack for comparisons of quantities that are equal in exact geometry
ZTOL = arb("1e-20")     # test for vectors that coincide in exact geometry
s3 = arb(3).sqrt()
pi = arb.pi()
rho = a / s3                      # |w|, horizontal offset of a hollow site
ro = (rho * rho + h * h).sqrt()   # out-of-plane nearest-neighbour length
amax = a                          # a > ro (checked below)


def lt(x, y):
    """Certified x < y for arb balls (raises if undecided)."""
    d = y - x
    if d > 0:
        return True
    if d < 0:
        return False
    raise ValueError("undecided comparison: %s vs %s" % (x, y))


def lmin(cur, s):
    """Running minimum of certified lower bounds (returns an exact arb point)."""
    lo = s.lower()
    if cur is None or float(lo.mid()) < float(cur.mid()):
        return lo
    return cur


def vec(x, y, z):
    return (arb(x), arb(y), arb(z))


def add(u, v):
    return tuple(p + q for p, q in zip(u, v))


def sub(u, v):
    return tuple(p - q for p, q in zip(u, v))


def neg(u):
    return tuple(-p for p in u)


def norm2(u):
    return u[0] * u[0] + u[1] * u[1] + u[2] * u[2]


def norm(u):
    return (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt()


zero = arb(0)
e1 = (a, zero, zero)
e2 = (a / 2, a * s3 / 2, zero)
w = (a / 2, a / (2 * s3), zero)
inplane = [e1, e2, sub(e2, e1), neg(e1), neg(e2), sub(e1, e2)]
wj = [w, sub(w, e1), sub(w, e2)]
up = [(p[0], p[1], h) for p in wj]
down = [(p[0], p[1], -h) for p in wj]
shellA = inplane + up + down          # anticuboctahedron of an A site
shellB = [neg(x) for x in shellA]     # B site: shell_B = -shell_A
# first shell of a c-type atom in a rigid stacking (layer below at +w, above at -w)
shellC = inplane + [(p[0], p[1], -h) for p in wj] + [(-p[0], -p[1], h) for p in wj]


def section(t):
    print()
    print("== " + t + " ==")


def geometry():
    section("G. geometry of the reference shells")
    print("a  =", a.str(20), "  h =", h.str(20))
    print("rho = a/sqrt3 =", rho.str(15), "  r_out =", ro.str(15))
    assert lt(ro, a)
    for X in shellA:
        n = norm(X)
        assert lt(n, a + TOL) and lt(ro - TOL, n)
    # G1: pair sums in shell_A.  Antipodal pairs: exactly the 3 in-plane pairs (+X,-X)
    anti = [(0, 3), (1, 4), (2, 5)]
    minsum = None
    for i in range(12):
        for j in range(i + 1, 12):
            if (i, j) in anti:
                continue
            s = norm(add(shellA[i], shellA[j]))
            minsum = lmin(minsum, s)
    print("G1 min |X_i+X_j| over non-antipodal pairs of shell_A >=", minsum.lower().str(12),
          " (rho =", rho.str(12) + ")")
    assert lt(rho - TOL, minsum)
    # out-of-plane vectors have no antipode inside shell_A: sum has z=+-2h, or z=0 and
    # horizontal part w_j+w_k with |w_j+w_k| >= rho > 0 (covered by G1).
    # G2: separations
    sep = None
    for i in range(12):
        for j in range(i + 1, 12):
            s = norm(sub(shellA[i], shellA[j]))
            sep = lmin(sep, s)
    print("G2 min |X_i-X_j| (distinct vectors of shell_A) >=", sep.lower().str(12))
    sepAB = None
    for X in shellA:
        for Z in shellB:
            if norm2(sub(X, Z)) < ZTOL:
                continue
            s = norm(sub(X, Z))
            if False:
                continue    # identical in-plane vectors
            sepAB = lmin(sepAB, s)
    print("G2 min |X-Z|, X in shell_A, Z in shell_B, X != Z >=", sepAB.lower().str(12))
    assert lt(rho - TOL, sepAB)
    # G3: c-type shell is centrally symmetric
    for X in shellC:
        assert any(norm2(add(X, Z)) < ZTOL for Z in shellC)
    print("G3 shell of a c-type atom is centrally symmetric (6 antipodal pairs): ok")
    # G4: HCP distance shells (A site at origin; B handled by symmetry shell_B=-shell_A)
    pts = []
    for k in range(-4, 5):
        off = w if k % 2 else (zero, zero, zero)
        for m1 in range(-6, 7):
            for m2 in range(-6, 7):
                if (k, m1, m2) == (0, 0, 0):
                    continue
                X = add(add(tuple(m1 * c for c in e1), tuple(m2 * c for c in e2)), off)
                X = (X[0], X[1], k * h)
                pts.append(norm(X))
    pts.sort(key=lambda r: float(r.mid()))
    first = pts[:12]
    rest = pts[12:]
    d2 = (4 * rho * rho + h * h).sqrt()
    m_rest = min(rest, key=lambda r: float(r.mid()))
    assert all(lt(x, arb("1.0")) for x in first)
    assert all(lt(d2 - TOL, r) for r in rest)
    second = [r for r in rest if r < d2 + TOL]
    third = [r for r in rest if not (r < d2 + TOL)]
    assert len(second) == 6 and all(lt(2 * h - TOL, r) for r in third)
    print("G4 HCP: exactly 6 sites at d2; all remaining enumerated sites at distance >= 2h =",
          (2 * h).str(12))
    print("G4 HCP: 12 sites below 1.0; every other site (|m|<=6,|k|<=4) at distance >= d2 =",
          d2.str(12), "; minimum found", m_rest.str(12))
    print("   (sites outside the enumerated box are farther than 4h =", (4 * h).str(8), ")")
    # in any rigid close-packed stacking with these a,h: layers +-1 contribute horizontal
    # distances rho, 2 rho, sqrt7 rho, ...; layers |k|>=2 are at height >= 2h; in-plane >= sqrt3 a
    print("   any rigid stacking: second shell = min(d2, 2h, sqrt3 a) =",
          min([d2, 2 * h, s3 * a], key=lambda r: float(r.mid())).str(12))
    assert lt(d2, 2 * h) and lt(d2, s3 * a)
    return minsum, sep, sepAB, d2


def windows(minsum, sep, sepAB, d2):
    section("W. windows for the three neighbourhood classes")
    delta = arb("0.085")
    tau950 = 2 * delta * a               # absolute, |y_i - y - Q X_i| <= 2 delta a
    # operator-norm constant: |S'u| <= B tau for all unit u, from |S'e| <= tau on in-plane NN
    # directions e and |S'(2h e_z)| <= 2 tau r_out (difference of an up and a down NN vector;
    # the sublattice mean shift cancels in this difference)
    cz = ro / h
    B = (arb(4) / 3 + cz * cz).sqrt()
    print("B = sqrt(4/3 + c_z^2), c_z = r_out/h:  c_z =", cz.str(12), " B =", B.str(12))
    print("-- class #950 (delta=0.085, fixed lattice): labelled NN distances in [r_out-2da, a+2da] =",
          "[%s, %s]" % ((ro - tau950).str(8), (a + tau950).str(8)))
    assert lt(a + tau950, d2)
    print("   antipodal test: 2*(2 delta a) =", (2 * tau950).str(8), "< rho:", lt(2 * tau950, minsum))
    t8 = arb(1) / 8
    print("-- class waves 1/8 (fixed scale): window [7 r_out/8, 9a/8] = [%s, %s]" %
          ((ro * (1 - t8)).str(8), (a * (1 + t8)).str(8)))
    assert lt(a * (1 + t8), d2)
    print("   antipodal test: 2 a/8 =", (2 * a * t8).str(8), "< rho:", lt(2 * a * t8, minsum))
    t16 = arb(1) / 16
    lam_lo = 1 / (1 + B * t16)
    lam_hi = 1 / (1 - B * t16)
    print("-- class waves free scale 1/16: lambda in [%s, %s] * (rho0/rhoY)^(1/3)" %
          (lam_lo.str(8), lam_hi.str(8)))
    wlo = lam_lo * (1 - t16) * ro
    whi = lam_hi * (1 + t16) * a
    print("   window at equal density: [%s, %s]" % (wlo.str(8), whi.str(8)))
    assert lt(whi, d2)
    nmin = None
    for N in range(2, 50):
        f = (arb(N) / (N - 1)) ** (arb(1) / 3)
        if lt(whi * f, d2):
            nmin = N
            break
    print("   vacancy density (N-1)/N: window top < d2 for all N >=", nmin)
    print("   antipodal test (relative, in units of the matched shell): 2/16 * a =",
          (2 * t16 * a).str(8), "< rho:", lt(2 * t16 * a, minsum))
    print("-- squeezed pair: need d < r_out - 2^(-1/6) =", (ro - arb(2) ** (arb(-1) / 6)).str(10))
    print("   lower ends of windows: 950", (ro - tau950).str(6), " waves", (ro * (1 - t8)).str(6),
          " free", wlo.str(6))
    # patching lemma constants
    section("P. constants of the patching lemma")
    tau0 = 1 / (8 * (1 + 2 * B))
    print("tau0 = 1/(8(1+2B)) =", tau0.str(12))
    print("closure 3 tau0 a =", (3 * tau0 * a).str(8), "< min separation", sep.lower().str(8), ":",
          lt(3 * tau0 * a, sep))
    print("type    3 tau0 a < rho:", lt(3 * tau0 * a, rho))
    cov = (rho * rho + h * h / 4).sqrt()
    t = arb(3) / 4
    print("covering radius bound sqrt(rho^2+h^2/4) =", cov.str(10), "; cov + 2 tau0 a =",
          (cov + 2 * tau0 * a).str(8), "< t = 3/4:", lt(cov + 2 * tau0 * a, t))
    print("t + cov =", (t + cov).str(8), "< third HCP shell 2h =", (2 * h).str(8), ":", lt(t + cov, 2 * h))
    rc = arb(6) / 5
    print("r_c = 6/5 > a(1+2 tau0) =", (a * (1 + 2 * tau0)).str(8), ":", lt(a * (1 + 2 * tau0), rc),
          "; r_c < d2(1-tau0)... not needed")
    kappa = ((a / h + 2 * rho / (s3 * h)) ** 2 + arb(4) / 3).sqrt()
    print("graph/euclid constant kappa =", kappa.str(10), "; kappa tau0 < 1:", lt(kappa * tau0, arb(1)))
    # Proposition 3, step 1: separations of non-adjacent labelled sites exceed the window top W
    delta = arb("0.085")
    t8, t16 = arb(1) / 8, arb(1) / 16
    sep3 = [("950  d2 - 2 delta a", d2 - 2 * delta * a, "1.2084", a + 2 * delta * a),
            ("1/8  d2 - 2a/8", d2 - 2 * a * t8, "1.1307", a * (1 + t8)),
            ("1/8  2h(1 - kappa/8)", 2 * h * (1 - kappa * t8), "1.1209", a * (1 + t8)),
            ("1/16 d2 - 2a/16 (x lambda)", d2 - 2 * a * t16, "1.2521", a * (1 + t16)),
            ("1/16 2h(1 - kappa/16) (x lambda)", 2 * h * (1 - kappa * t16), "1.3533", a * (1 + t16))]
    for name, val, claim, W in sep3:
        assert lt(arb(claim), val) and lt(W, arb(claim))
        print("Prop3 %-34s = %s >= %s > W = %s" % (name, val.str(10), claim, W.str(8)))
    print("polar-frame tolerance tau0 (1+2B) =", (tau0 * (1 + 2 * B)).str(12), "(= 1/8)")
    return B


# ---------------------------------------------------------------- stacking sums
Aarea = s3 / 2 * a * a
gstar = 2 * pi / a          # min |G| on hexagonal ring n is >= n * gstar
blen = 4 * pi / (s3 * a)
GAM = {3: arb(2), 6: arb(120)}


def fhat(p, g, z):
    return 2 * pi / GAM[p] * (g / (2 * z)) ** (p - 1) * (g * z).bessel_k(arb(p - 1))


def Fbound(p, g, z):
    x = g * z
    return 2 * pi / GAM[p] * (g / (2 * z)) ** (p - 1) * (2 * pi / x).sqrt() * \
        (-x + arb((p - 1) ** 2) / (2 * x)).exp()


def ring(n):
    out = []
    for m1 in range(-n, n + 1):
        for m2 in range(-n, n + 1):
            if max(abs(m1), abs(m2), abs(m1 - m2)) == n:
                out.append((m1, m2))
    assert len(out) == 6 * n
    return out


MR = 10


def Dp(p, z):
    """D_p(z) = sum_x [(|x+w|^2+z^2)^-p - (|x|^2+z^2)^-p] over the in-plane lattice."""
    s = arb(0)
    for n in range(1, MR + 1):
        for (m1, m2) in ring(n):
            if (m1 + m2) % 3 == 0:
                continue
            g = blen * arb(m1 * m1 + m2 * m2 - m1 * m2).sqrt()
            s += arb(-3) / 2 * fhat(p, g, z)
    # tail: rings n > MR, |coefficient| <= 3/2
    gz = gstar * z
    assert lt(arb(p) - arb(1.5), gz)          # F decreasing in g
    t1 = 6 * (MR + 1) * Fbound(p, (MR + 1) * gstar, z)
    q = (arb(MR + 2) / (MR + 1)) ** (arb(p) - arb(0.5)) * (-gz).exp()
    assert lt(q, arb(1))
    tail = arb(3) / 2 * t1 / (1 - q)
    s = s + arb(0, tail.upper())
    return s / Aarea


def Tbound(z):
    """Upper bound for |D_6(z)| + 2|D_3(z)| from Fbound on all rings."""
    tot = arb(0)
    for p, c in ((6, 1), (3, 2)):
        gz = gstar * z
        assert lt(arb(p) - arb(1.5), gz)
        s = arb(0)
        for n in range(1, MR + 1):
            s += 6 * n * Fbound(p, n * gstar, z)
        q = (arb(MR + 2) / (MR + 1)) ** (arb(p) - arb(0.5)) * (-gz).exp()
        s += 6 * (MR + 1) * Fbound(p, (MR + 1) * gstar, z) / (1 - q)
        tot += c * arb(3) / 2 * s
    return tot / Aarea


KMAX = 30


def layer_D():
    section("D. layer-pair differences D(kh) = U_diff - U_same (Poisson + Arb Bessel K)")
    D = {}
    for k in range(2, KMAX + 1):
        z = k * h
        D[k] = Dp(6, z) - 2 * Dp(3, z)
        if k <= 8:
            print("D(%2dh) = %s" % (k, D[k].str(15)))
    assert all(D[k] > 0 for k in D)
    print("D(kh) > 0 certified for every k = 2..%d" % KMAX)
    q = (-gstar * h).exp()
    T = Tbound((KMAX + 1) * h)
    tail1 = T / (1 - q)                               # sum_{k>K} |D(kh)|
    tailk = T * (arb(KMAX) / (1 - q) + q / ((1 - q) ** 2))   # sum_{k>K} (k-1)|D(kh)|
    print("sum_{k>%d} |D(kh)| <= %s ;  sum_{k>%d} (k-1)|D(kh)| <= %s" %
          (KMAX, tail1.upper().str(5), KMAX, tailk.upper().str(5)))
    return D, tail1, tailk


def delta_seq(sym):
    """Steps Delta_j in {+1,-1} for a Jagodzinski symbol repeated; period 2*len."""
    L = 2 * len(sym)
    d = [1]
    for j in range(1, L):
        t = sym[j % len(sym)]
        d.append(d[-1] if t == "c" else -d[-1])
    # periodicity: the step after the last equals d[0]
    t = sym[L % len(sym)]
    nxt = d[-1] if t == "c" else -d[-1]
    assert nxt == d[0], sym
    return d


def sigma_table(d):
    T = len(d)
    sig = {}
    for i in range(T):
        for k in range(2, KMAX + 1):
            s = sum(d[(i + j) % T] for j in range(k)) % 3
            sig[(i, k)] = (1 if s != 0 else 0) - (1 if k % 2 else 0)
    return sig


def stack_energy(sym, D, tail1):
    d = delta_seq(sym)
    T = len(d)
    sig = sigma_table(d)
    E = arb(0)
    for i in range(T):
        for k in range(2, KMAX + 1):
            if sig[(i, k)]:
                E += sig[(i, k)] * D[k]
    E = E / T + arb(0, tail1.upper())
    site = []
    for i in range(T):
        s = arb(0)
        for k in range(2, KMAX + 1):
            s += sig[(i, k)] * D[k] + sig[((i - k) % T, k)] * D[k]
        site.append(s / 2 + arb(0, tail1.upper()))
    return E, site, d


def stackings(D, tail1, tailk):
    section("S. rigid close-packed stackings, layers of R* (energy per atom minus e*)")
    Cplus = arb(0)
    for k in range(2, KMAX + 1):
        Cplus += (k - 1) * abs(D[k])
    Cplus = Cplus + arb(0, tailk.upper())
    print("C+ = sum_k (k-1)|D(kh)| =", Cplus.str(12), " upper end", Cplus.upper().str(8))
    # General N (see record, section 3): per period of N layers, a pair at layer distance k
    # differs from HCP only if a c layer lies strictly between its layers; at most min(N,k-1)
    # such pairs, each changing the energy by sigma*D(kh) with |sigma| <= 1; for k = 2 the pair
    # straddling the c layer has sigma = +1.  Hence for every N >= 2
    #   2 D(2h) - C+ <= N (E - e*) <= C+ .
    lowN = 2 * D[2] - Cplus
    print("2 D(2h) - C+ =", lowN.str(12), " > 0:", lt(arb(0), lowN),
          " => 0 < E(h^(N-1)c) - e* <= C+/N for every N >= 2")
    # For N >= 4 all pairs with k <= N+1 cross at most one c layer: k = 2m contributes m D(2mh)
    # (m = 1, 2 always present), odd k contribute 0; the rest is bounded by sum_{k>=6} (k-1)|D|.
    rest6 = sum(((k - 1) * abs(D[k]) for k in range(6, KMAX + 1)), arb(0)) + arb(0, tailk.upper())
    main4 = D[2] + 2 * D[4]
    print("N >= 4: |N(E-e*) - (D(2h)+2D(4h))| <= sum_{k>=6}(k-1)|D(kh)|;  D(2h)+2D(4h) =",
          main4.str(15), "; bound", rest6.upper().str(5))
    print("        so N(E-e*) in [%s, %s] for every N >= 4" %
          ((main4 - rest6).lower().str(14), (main4 + rest6).upper().str(14)))
    names = [("h", "HCP (control, must be 0)"), ("c", "FCC stacking (3C)"), ("hc", "4H"),
             ("hcc", "6H"), ("hhc", "9R")]
    for sym, nm in names:
        E, site, _ = stack_energy(sym, D, tail1)
        smin = min(site, key=lambda r: float(r.mid()))
        print("%-26s E-e* = %s   min site energy - e* = %s" % (nm, E.str(12), smin.str(10)))
    print("h^(N-1)c (one c layer per N layers):")
    print("   N   E-e*              N*(E-e*)          min_i site-e*     sign of min")
    for N in list(range(2, 13)) + [16, 20, 30, 40, 60]:
        sym = "h" * (N - 1) + "c"
        E, site, d = stack_energy(sym, D, tail1)
        smin = min(site, key=lambda r: float(r.mid()))
        sg = "<0 (proved)" if smin < 0 else (">0 (proved)" if smin > 0 else "undecided")
        print("  %2d  %s  %s  %s  %s" % (N, E.str(10), (N * E).str(10), smin.str(10), sg))
        assert E > 0
        assert lt(E, Cplus / N)
    # site energies around one isolated c layer (N = 30), layers relative to the c layer
    N = 30
    sym = "h" * (N - 1) + "c"
    E, site, d = stack_energy(sym, D, tail1)
    T = len(d)
    # layer j is c iff d[j] == d[j-1]
    cl = [j for j in range(T) if d[j] == d[j - 1]][0]
    print("site energies minus e* near an isolated c layer (N=30), offset from the c layer:")
    for off in range(-5, 6):
        print("   %+d  %s" % (off, site[(cl + off) % T].str(10)))
    tot = sum((site[i] for i in range(T)), arb(0)) / T
    print("   check: mean of site energies =", tot.str(10), " vs E-e* =", E.str(10))
    # the c-type atom: sigma_{c,k} = 0 for all k <= N (both directions), so
    # |site_c - e*| <= sum_{k>N} |D(kh)|
    print("c-type atom of h^(N-1)c: |site energy - e*| <= sum_{k>N}|D(kh)|:")
    for N in (2, 3, 4, 6, 10, 20, 30):
        sym = "h" * (N - 1) + "c"
        E, site, d = stack_energy(sym, D, tail1)
        T = len(d)
        cls = [j for j in range(T) if d[j] == d[j - 1]]
        sig = sigma_table(d)
        for j in cls:
            assert all(sig[(j, k)] == 0 and sig[((j - k) % T, k)] == 0 for k in range(2, min(N, KMAX) + 1))
        bnd = sum((abs(D[k]) for k in range(N + 1, KMAX + 1)), arb(0)) + tail1
        print("   N=%2d  bound %s   site(c) - e* = %s   adjacent layers: %s" %
              (N, bnd.upper().str(5), site[cls[0]].str(8), site[(cls[0] + 1) % T].str(10)))


def write_json(outdir):
    import os
    from decimal import Decimal, getcontext
    getcontext().prec = 50
    A = Decimal(A_DEC)
    H = Decimal(H_DEC)
    r3 = Decimal(3).sqrt()
    for sym, nm in (("h", "hcp"), ("c", "fcc_stack"), ("hc", "4h"), ("hhc", "9r")):
        d = delta_seq(sym)
        T = len(d)
        S = sum(d)
        p = [0]
        for j in range(T - 1):
            p.append(p[-1] + d[j])
        # cell: A1 = a e1, A2 = a e2, A3 = S w + T h e_z ; w = (A1+A2)/3
        wx, wy = A / 2, A / (2 * r3)
        cell = [[str(A), "0", "0"], [str(A / 2), str(A * r3 / 2), "0"],
                [str(S * wx), str(S * wy), str(T * H)]]
        atoms = []
        for j in range(T):
            # r = p_j w + j h e_z = f1 A1 + f2 A2 + (j/T) A3  ->  f1 = f2 = (p_j - j S / T)/3
            num = p[j] * T - j * S
            den = 3 * T
            g = gcd(abs(num), den) or 1
            f = "%d/%d" % (num // g, den // g)
            atoms.append([f, f, "%d/%d" % (j, T)])
        import json
        with open(os.path.join(outdir, nm + ".json"), "w") as fh:
            json.dump({"cell": cell, "atoms": atoms}, fh)
        print("wrote", nm + ".json")


def control_realspace(D):
    section("C. floating-point control: direct real-space layer sums (not part of the proof)")
    import numpy as np
    af, hf = float(a.mid()), float(h.mid())
    R = 600
    m = np.arange(-R, R + 1)
    m1, m2 = np.meshgrid(m, m, indexing="ij")
    x = af * (m1 + 0.5 * m2)
    y = af * (np.sqrt(3) / 2 * m2)
    wx, wy = af / 2, af / (2 * np.sqrt(3))
    for k in (2, 3, 4):
        z2 = (k * hf) ** 2
        r2s = x * x + y * y + z2
        r2d = (x + wx) ** 2 + (y + wy) ** 2 + z2
        V = lambda r2: r2 ** -6 - 2 * r2 ** -3
        diff = np.sum(V(r2d) - V(r2s))
        print("k=%d: direct sum (|m|<=%d) %.10e   Poisson/Arb %s" % (k, R, diff, D[k].str(10)))


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "json":
        write_json(sys.argv[2])
        sys.exit(0)
    ms, sp, sab, d2 = geometry()
    windows(ms, sp, sab, d2)
    D, t1, tk = layer_D()
    stackings(D, t1, tk)
    control_realspace(D)
