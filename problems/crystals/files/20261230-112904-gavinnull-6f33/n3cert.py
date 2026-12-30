# Rigorous (Arb ball arithmetic) certificate for the THREE-step comparison
#   A[ E - (1/3) sum_j E_B(p_j,h_j) ] >= cS * S + cD * Dm
# for three-atom cells (steps (p_j,h_j), j in Z/3) over a reduced plane lattice P
# with a0 <= a <= b <= bmax and L <= h_j <= U.  Here
#   S  = sum_{b=1,2} (1/3) sum_i W(t_b, eta_i) (1 - cos 2 pi k_b.(p_i+p_{i+1})),
#   Dm = (1/3) sum_j (h_j - Hbar)^2,  eta_i = h_i + h_{i+1}.
# The analytic reduction is in the record; this program bounds every constant.
# Bessel majorants P_d, W, B_j, M_j, the n=2 constants K, mu, a1, a2, T are the
# ones of X. Bai, PROOF.md (pc-90740, commit f1cbecf), section "Two-gap
# comparison"; the n>=3 costs are new (three-step phase constants C_n, E_n).
#
# usage: python3 n3cert.py [a0 bmax L U nslabs tcells hcells nfine nmax tau3 tau4 tau]
import sys, math
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 128
PI = arb.pi()
A = sys.argv[1:]
def arg(i, d): return A[i] if len(A) > i else d
A0 = arb(arg(0, "0.855")); BMAX = arb(arg(1, "1.032"))
L = arb(arg(2, "0.62")); U = arb(arg(3, "0.90")); NSLAB = int(arg(4, "6"))
TC = int(arg(5, "32")); HC = int(arg(6, "64"))      # cells in t and in Hbar
NFINE = int(arg(7, "6")); NMAX = int(arg(8, "30"))
TAU = {3: arb(arg(9, "0.1")), 4: arb(arg(10, "0.1"))}; TAUD = arb(arg(11, "0.1"))
Z = 2 * L; Y = 2 * U
LMAX = 12        # explicit dual shells, geometric tail beyond
CELLS2 = 256     # cells for the n = 2 constants (as in the paper)
PW = 10          # power bound for shell / layer ratios


def P(d, x):
    tot = arb(1); term = arb(1)
    for i in range(1, d + 1):
        term = term * (4 * d * d - (2 * i - 1) ** 2) / (8 * i * x)
        tot += term
    return tot

def W(t, z): return PI ** 3 * (t / z) ** 2 / (t * z).sqrt() * (-2 * PI * t * z).exp()
def B(j, t, z): return W(t, z) * (2 * PI * t) ** j * (PI * t / z) ** 3 * P(5 + j, 2 * PI * t * z) / 120
def M(j, t, z): return B(j, t, z) + W(t, z) * (2 * PI * t) ** j * P(2 + j, 2 * PI * t * z)
def Cl(l): return arb(16 * l ** 3 + 2 * l) / 3
def hi(x): return arb(x.upper())
def lo(x): return arb(x.lower())
def amax(a, b): return a if (b is None or a > b) else b
def ball(x0, x1): return (x0 + x1) / 2 + arb(0, rad=hi((x1 - x0) / 2))


# ---- trigonometric phase constants for N = 3 (proved in the record) ----
def Cn(n): return arb(n * n // 4)                     # |Phi_n| <= C_n Q

def En(n):
    """mean_k (X_k - Xbar)^2 <= E_n Q ;  returns (E_n, s_n) with s_n the actual
    height-deviation sign of the n-step sums (0, +1, -1 for n = 0, 1, 2 mod 3)."""
    m, r = divmod(n, 3)
    if r == 0:
        s, c1, c2 = 0, 0, 0
        npr = n if m % 2 else 0
    elif r == 1:
        s, c1, c2 = 1, m, m + 1
        npr = n if m % 2 == 0 else 0
    else:
        s, c1, c2 = -1, m + 1, m
        npr = n if m % 2 else 0
    if npr == 0 and s == 0:
        return arb(0), s
    w = abs(s) * c2 + npr
    EA = Fraction(2, 3) * (2 * abs(s) * c1 + w) ** 2
    EB = Fraction(8, 3) * (abs(s) + npr) ** 2
    e = min(EA, EB)
    return arb(e.numerator) / e.denominator, s


def n2_constants(r, R):
    def e_cell(x0, y0):
        return (PI * y0 / Z) ** 3 * P(5, 2 * PI * x0 * Z) / 120 - 1 - 15 / (16 * PI * y0 * Y)
    def cmax(f, a, b):
        best = None
        for i in range(CELLS2):
            best = amax(hi(f(a + (b - a) * i / CELLS2, a + (b - a) * (i + 1) / CELLS2)), best)
        return best
    w = W(R, Z)
    mu = -cmax(e_cell, r, R)
    J1 = cmax(lambda x0, y0: W(x0, Z) * e_cell(x0, y0) / w, R, 2 * r)
    J2 = cmax(lambda x0, y0: W(x0, Z) * e_cell(x0, y0) / w, 2 * r, 3 * r)
    a2 = amax(hi(B(0, 3 * r, Z) / w), J2)
    a1 = amax(J1, a2)
    tail = shell_tail(lambda l: Cl(l) * B(0, l * r, Z) / w, 3, r * Z)
    T = 2 * mu - 4 * a1 - 44 * a2 - tail
    return mu, a1, a2, T


def shell_tail(fn, lmin, rz):
    """sum_{l>=lmin} fn(l); fn(l) has successive ratio <= ((l+1)/l)^PW e^{-2 pi rz}."""
    tot = arb(0)
    for l in range(lmin, LMAX + 1):
        tot += fn(l)
    q = (arb(LMAX + 1) / LMAX) ** PW * (-2 * PI * rz).exp()
    assert q < 1
    return tot + fn(LMAX + 1) / (1 - q)


def z2of(H):
    """upper bound for eta_max = 3 Hbar - h_min <= min(3 Hbar - L, 2U)"""
    # every ratio below increases with eta_max, so a single upper value suffices
    a = hi(3 * H - L); b = hi(2 * U)
    return a if a < b else b


def ratio1(j, t, H, n):
    """M_j(t, nH)/W(t, z2), z2 = eta_max ; enclosure for balls t, H"""
    z = n * H; z2 = z2of(H)
    x = 2 * PI * t * z
    return ((z2 / z) ** arb("2.5") * (-2 * PI * t * (z - z2)).exp() * (2 * PI * t) ** j
            * (P(2 + j, x) + (PI * t / z) ** 3 * P(5 + j, x) / 120))


def G_fine(j, n, r, R):
    """sup over t in [r,R], Hbar in [L,U] of M_j(t,nH)/W(t,eta_max)  (l = 1),
    and for l >= 2 the shell sum sum_l C_l sup_H M_j(lr,nH)/W(R,eta_max)."""
    g1 = None
    Hs = [ball(L + (U - L) * i / HC, L + (U - L) * (i + 1) / HC) for i in range(HC)]
    ts = [ball(r + (R - r) * i / TC, r + (R - r) * (i + 1) / TC) for i in range(TC)]
    for H in Hs:
        for t in ts:
            g1 = amax(hi(ratio1(j, t, H, n)), g1)
    def term(l):
        best = None
        for H in Hs:
            z = n * H; z2 = z2of(H)
            best = amax(hi(M(j, l * r, z) / W(R, z2)), best)
        return Cl(l) * best
    # successive ratio in l: M_j(lr, z) ratio <= ((l+1)/l)^PW e^{-2 pi r z}, z >= nL
    rest = shell_tail(term, 2, r * n * L)
    return g1, rest


def G_crude(j, n, r, R):
    """closed-form bound (each factor bounded separately), used for n > NFINE"""
    rho = (3 * U - L) / (n * U)
    x = 2 * PI * r * n * L
    g1 = rho ** arb("2.5") * (-2 * PI * r * (n - 2) * L).exp() * (2 * PI * R) ** j * (
        P(2 + j, x) + (PI * R / (n * L)) ** 3 * P(5 + j, x) / 120)
    def term(l):
        t = l * r; xl = 2 * PI * t * n * L
        assert l * r * n > 3 * R
        return Cl(l) * ((t / R) ** arb("1.5") * rho ** arb("2.5")
                        * (-2 * PI * L * (t * n - 2 * R)).exp() * (2 * PI * t) ** j
                        * (P(2 + j, xl) + (PI * t / (n * L)) ** 3 * P(5 + j, xl) / 120))
    rest = shell_tail(term, 2, r * n * L)
    return g1, rest


def costs(n, r, R, fine):
    """(horizontal coefficient of S, vertical coefficient of Dm) for this n"""
    C = Cn(n); E, s = En(n)
    tau = TAU.get(n, TAUD)
    G = G_fine if fine else G_crude
    g10, r0 = G(0, n, r, R)
    hor = C * (6 * g10 + r0)
    ver = shell_tail(lambda l: 8 * l * (arb(s * s + n * n) / 2) * M(2, l * r, n * L), 1, r * n * L)
    if E > 0:
        g11, r1 = G(1, n, r, R)
        hor += tau * E / 2 * (6 * g11 + r1)
        ver += shell_tail(lambda l: 8 * l * M(1, l * r, n * L) / (2 * tau), 1, r * n * L)
    return hor, ver


def tail_costs(n, r, R):
    """crude costs with n-independent formulas for the geometric n-tail:
    C_n <= n^2/4, E_n <= (8/3)(n+1)^2, s^2+n^2 <= n^2+1, tau = TAUD"""
    C = arb(n * n) / 4; E = arb(8 * (n + 1) ** 2) / 3; tau = TAUD
    g10, r0 = G_crude(0, n, r, R); g11, r1 = G_crude(1, n, r, R)
    hor = C * (6 * g10 + r0) + tau * E / 2 * (6 * g11 + r1)
    ver = shell_tail(lambda l: 8 * l * (arb(n * n + 1) / 2 * M(2, l * r, n * L)
                                        + M(1, l * r, n * L) / (2 * tau)), 1, r * n * L)
    return hor, ver


def slab(jj):
    b0 = A0 + (BMAX - A0) * jj / NSLAB
    b1 = A0 + (BMAX - A0) * (jj + 1) / NSLAB
    r = 1 / b1.sqrt()
    R = 1 / (A0 - A0 ** 2 / (4 * b0)).sqrt()
    assert 2 * PI * r * Z > arb("6.5") and R < 2 * r
    sumB2 = shell_tail(lambda l: 8 * l * B(2, l * r, Z), 1, r * Z)
    K = PI * (20 - 22 / Z ** 6) / Z ** 6 - sumB2
    kappa = K * (Z / Y) ** 6
    gainD = 3 * kappa / 2
    mu, a1, a2, T = n2_constants(r, R)
    out = dict(j=jj, b0=b0, b1=b1, r=r, R=R, K=K, gainD=gainD, mu=mu, a1=a1, a2=a2, T=T)
    hs = arb(0); vs = arb(0); per = []
    for n in range(3, NMAX + 1):
        h, v = costs(n, r, R, n <= NFINE)
        per.append((n, h, v)); hs += h; vs += v
    # n-tail: in tail_costs(n) the prefactors n^2/4, (8/3)(n+1)^2, (n^2+1)/2 grow by at most
    # ((n+1)/n)^2 per step, every exponential factor shrinks by at least e^{-2 pi r L}, and all
    # other n-dependent factors are nonincreasing; so the ratio is <= q below for n >= NMAX+1.
    n1 = NMAX + 1
    q = (arb(n1 + 2) / n1) ** 2 * (-2 * PI * r * L).exp()
    assert q < 1
    th, tv = tail_costs(n1, r, R)
    hs += th / (1 - q); vs += tv / (1 - q)
    out.update(per=per, hsum=hs, vsum=vs, cS=T - hs, cD=gainD - vs)
    return out


def dec(e, down, digits=8):
    man, ex = e.man_exp()
    v = Fraction(int(man)) * Fraction(2) ** int(ex)
    if v == 0:
        return "0"
    k = digits - 1 - math.floor(math.log10(abs(v)))
    sv = v * Fraction(10) ** k
    nn = math.floor(sv) if down else math.ceil(sv)
    neg = nn < 0; t = str(abs(nn))
    if k > 0:
        t = t.rjust(k + 1, "0"); t = t[:-k] + "." + t[-k:]
    else:
        t = t + "0" * (-k)
    return ("-" if neg else "") + t

def show(x): return "[%s, %s]" % (dec(lo(x), True), dec(hi(x), False))


if __name__ == "__main__":
    print("args a0 bmax L U nslabs tcells hcells nfine nmax tau3 tau4 tau =",
          [str(x) for x in (A0.mid(), BMAX.mid(), L.mid(), U.mid())], NSLAB, TC, HC, NFINE, NMAX,
          TAU[3].mid().str(5), TAU[4].mid().str(5), TAUD.mid().str(5), " prec", ctx.prec)
    ok = True
    for jj in range(NSLAB):
        d = slab(jj)
        print("slab %d  b in %s..%s  r %s  R %s" % (jj, d["b0"].str(6, radius=False), d["b1"].str(6, radius=False),
                                                 show(d["r"]), show(d["R"])))
        for k in ("K", "gainD", "mu", "a1", "a2", "T"):
            print("   %-6s %s" % (k, show(d[k])))
        for n, h, v in d["per"][:4]:
            print("   n=%-3d hor %s  ver %s" % (n, show(h), show(v)))
        print("   sum hor %s  sum ver %s" % (show(d["hsum"]), show(d["vsum"])))
        print("   cS %s   cD %s   pass %s" % (show(d["cS"]), show(d["cD"]), d["cS"] > 0 and d["cD"] > 0))
        ok = ok and d["cS"] > 0 and d["cD"] > 0
        sys.stdout.flush()
    print("ALL SLABS PASS:", ok)
