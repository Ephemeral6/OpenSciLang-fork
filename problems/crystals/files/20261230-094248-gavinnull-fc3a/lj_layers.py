"""Ball-arithmetic (python-flint arb) layer sums for flat triangular layers, V(r)=r^-12-2r^-6.

Unit triangular lattice L1 = Z e1 + Z e2, e1=(1,0), e2=(1/2,sqrt3/2), cell area A1=sqrt3/2.
Reciprocal vector k(m,n): k.e1 = 2 pi m, k.e2 = 2 pi n, |k| = KH0*sqrt(m^2-mn+n^2), KH0 = 4 pi/sqrt3.
Hollow w = (e1+e2)/3 has phase k.w = 2 pi (m+n)/3.

For a layer of side a at height z and lateral offset s (all physical units)
  U(s,z) = sum_{x in a L1} V(sqrt(|x+s|^2+z^2)) = a^-12 P6(s/a,z/a) - 2 a^-6 P3(s/a,z/a),
  P_s(S,Z) = (1/A1) sum_{k in L1*} F_s(|k|,Z) cos(k.S)      (Poisson summation),
  F_s(K,Z) = 2 pi/(s-1)! (K/(2Z))^(s-1) K_{s-1}(K Z)  (K>0),  F_s(0,Z) = pi Z^(2-2s)/(s-1),
the 2D Fourier transform of (Z^2+|x|^2)^-s.  d/dZ F_t = -2 t Z F_{t+1} (also for K=0).
"""
from flint import arb, ctx
import math

ctx.prec = 120
PI = arb.pi()
SQ3 = arb(3).sqrt()
A1 = SQ3 / 2
KH0 = 4 * PI / SQ3


def fact(n):
    return math.factorial(n)


def F(t, K, Z):
    """2D FT of (Z^2+|x|^2)^-t at frequency K (arb or 0), Z arb > 0."""
    if isinstance(K, int) and K == 0:
        return PI * Z ** (2 - 2 * t) / (t - 1)
    return 2 * PI / fact(t - 1) * (K / (2 * Z)) ** (t - 1) * (K * Z).bessel_k(t - 1)


def dterms(s, n):
    """n-th Z-derivative of F_s as list of (coef, p, t): sum coef * Z^p * F_t."""
    terms = {(0, s): 1}
    for _ in range(n):
        new = {}
        for (p, t), c in terms.items():
            if p:
                new[(p - 1, t)] = new.get((p - 1, t), 0) + c * p
            new[(p + 1, t + 1)] = new.get((p + 1, t + 1), 0) - 2 * t * c
        terms = {k: v for k, v in new.items() if v}
    return [(c, p, t) for (p, t), c in terms.items()]


def dF(s, n, K, Z):
    return sum((c * Z ** p * F(t, K, Z) for c, p, t in dterms(s, n)), arb(0))


def dF_abs_upper(s, n, Kmin, Kmax, Zlo):
    """Upper bound for |d^n/dZ^n F_s(K,Z)| for all K in [Kmin,Kmax] (Kmin>0) and Z >= Zlo,
    using K_nu(X) <= sqrt(pi/(2X)) exp(-X + nu^2/(2X)) (from cosh t >= 1 + t^2/2) and the
    monotone decrease in Z of every |term| Z^p F_t with p - (t-1) < 0 (checked)."""
    tot = arb(0)
    for c, p, t in dterms(s, n):
        nu = t - 1
        assert p - nu < 0
        X = Kmin * Zlo
        kb = (PI / (2 * X)).sqrt() * (-X + arb(nu * nu) / (2 * X)).exp()
        tot += abs(c) * Zlo ** p * 2 * PI / fact(nu) * (Kmax / (2 * Zlo)) ** nu * kb
    return tot


def ring(r):
    """Reciprocal index pairs (m,n) with max(|m|,|n|,|m-n|) = r (exactly 6r of them)."""
    out = [(m, n) for m in range(-r, r + 1) for n in range(-r, r + 1)
           if max(abs(m), abs(n), abs(m - n)) == r]
    assert len(out) == 6 * r
    return out


def Nform(m, n):
    return m * m - m * n + n * n


def classes(Rc):
    """Group all k with ring <= Rc by N = m^2-mn+n^2 (F_s depends only on N).
    Each group is invariant under the 60-degree rotation (m,n) -> (m-n,m) of the reciprocal
    lattice, so it is a union of 3-fold orbits; this is what makes the truncated sums keep a
    zero gradient at the hollow site."""
    cl = {}
    for r in range(1, Rc + 1):
        for (m, n) in ring(r):
            cl.setdefault(Nform(m, n), []).append((m, n))
    for N, ks in cl.items():
        st = set(ks)
        assert all((m - n, m) in st for (m, n) in ks), N
    return cl


def ring_tail(Rc, f_ring, ratio_deg, alpha, R2=60):
    """sum_{r>Rc} f_ring(r) with f_ring an upper bound per ring; explicit to Rc+R2, then a
    geometric remainder valid if ((r+1)/r)^deg * exp(-alpha) <= 1/2 for r >= Rc+R2."""
    tot = arb(0)
    for r in range(Rc + 1, Rc + R2 + 1):
        tot += f_ring(r)
    rr = Rc + R2
    q = arb((rr + 1) / rr) ** ratio_deg * (-alpha).exp()
    assert q.upper() < 0.5
    tot += 2 * f_ring(rr + 1)
    return tot


def Q(p, q=1):
    """Exact rational p/q as an arb ball."""
    return arb(p) / q


def ival(lo, hi):
    """Ball containing the real interval [lo, hi] (lo, hi arb)."""
    return lo.union(hi)
