"""Exact matching via a contraction, local signs, and global inequalities.
Python 3.9+, standard library. Run with -B and assertions enabled.
"""
from fractions import Fraction as Q
from floor import M, I, interval as iv, r, normals, dot
import floor
import ceiling


def span(a, b):
    return I(iv(a).a, iv(b).b)


def magnitude(v):
    return Q(max(-v.a, v.b), M)


class Jet:
    """Value and first two directional derivatives as outward intervals."""
    def __init__(self, v, p=0, q=0):
        self.v, self.p, self.q = map(iv, (v, p, q))

    def __add__(self, other):
        b = jet(other)
        return Jet(self.v+b.v, self.p+b.p, self.q+b.q)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.p, -self.q)

    def __sub__(self, other):
        return self+(-jet(other))

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        b = jet(other)
        return Jet(self.v*b.v, self.p*b.v+self.v*b.p,
                   self.q*b.v+2*self.p*b.p+self.v*b.q)

    __rmul__ = __mul__

    def reciprocal(self):
        h = 1/self.v
        return Jet(h, -self.p*h*h, (2*self.p*self.p*h-self.q)*h*h)

    def __truediv__(self, other):
        return self*jet(other).reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal()*other

    def sqrt(self):
        h = self.v.sqrt()
        p = self.p/(2*h)
        return Jet(h, p, (self.q-2*p*p)/(2*h))


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def H(X, w, k):
    # Direct paired terms at interior w.
    L = (8*w*(1-w)).sqrt()

    def f(v, a):
        return (v+X*(k*a+(1-v-a)/k)).sqrt()
    v1, v2 = (2-w+L)/3, (2-w-L)/3
    return (8*f((1-w)/2, Q(1, 2))+4*f(w, 0)
            +6*Jet(3).sqrt()*(f(v1, 0)+f(v2, 0)+2*f(w/3, Q(2, 3))))


def endpoint(x, j):
    if j == 0:
        return 8*((1+x)/2).sqrt()+12*(2+x).sqrt()+(4+12*Jet(3).sqrt())*x.sqrt()
    return 12*((1+2*x)/3).sqrt()+6*Jet(3).sqrt()+6*(3*(1+8*x)).sqrt()


def system(z):
    x = Jet(r*r)

    def eval_dir(indices):
        d, w, k = [Jet(a, int(i in indices)) for i, a in enumerate(z)]
        return H(d*d*d*x, w, k)-d*endpoint(x, 0)
    u = [eval_dir([i]) for i in range(3)]
    residual = [u[0].v, u[1].p, u[2].p]

    def mixed(i, j):
        if i == j:
            return u[i].q
        return (eval_dir([i, j]).q-u[i].q-u[j].q)/2
    jac = [[a.p for a in u]]+[[mixed(i, j) for j in range(3)] for i in (1, 2)]
    return residual, jac


def contract():
    center = list(map(Q, ["1.000081086600131380777457",
                          ".181802888884777823838570",
                          ".985935145144067761436078"]))
    radius = Q(1, 10**20)
    box = [span(c-radius, c+radius) for c in center]
    A = [[iv(v) for v in row.split()] for row in (
        "-.1247107062410657 0 0",
        ".360792980011131 -6.073256932750796 -.5303108285980669",
        ".02211773175410342 -.5303108285980669 .0503299220853868")]
    f, _ = system(center)
    _, J = system(box)
    eta = max(magnitude(dot(row, f)) for row in A)
    rho = max(sum(magnitude(int(i == j)-dot(row, col))
                  for j, col in enumerate(zip(*J))) for i, row in enumerate(A))
    print("Residual and contraction bounds", float(eta), float(rho))
    assert eta < radius/2 and rho < Q(1, 2)
    return box


def section(t, box):
    d, w, k = map(Jet, box)
    X = d*d*d*Jet(r*r)
    den = (2*(1+t*t)).sqrt()
    a, b = (1+t)/den, (1-t)/den
    g, z = (1-w).sqrt(), w.sqrt()
    frame = ((a*g, b*g, z), (b, -a, 0), (a*z, b*z, -g))
    C = A = B = E = Jet(0)
    for weight, normal in normals:
        u, i, j = [dot(p, normal) for p in frame]
        # In the second frame vector the last coordinate is an integer zero.
        ratio = Jet(weight)/(u*u+X*(k*i*i+j*j/k)).sqrt()
        C += ratio*u*u
        A += ratio*i*i
        B += ratio*i*j
        E += ratio*j*j
    return C+2*X*(A*E-B*B*(k+2+1/k)/4).sqrt()-d*endpoint(Jet(r*r), 0)


def local(box):
    d, w, k = box
    alpha = (1-k)/(1-3*w)
    assert magnitude(d-iv(ceiling.D)) < Q(1, 10**16)
    assert magnitude(alpha-iv(ceiling.alpha)) < Q(1, 10**16)
    small = section(Jet(span(0, ".000001"), 1), box).q
    print("Lower gap second derivative lower bound", small.a/M)
    assert small.a > 0
    xband, wband = span(".506916", ".506918"), span(".18175", ".18185")
    assert xband.a < (r*r).a <= (r*r).b < xband.b
    assert wband.a < w.a <= w.b < wband.b

    def G(x, v, j):
        return H(Jet(d*d*d)*x, v, 1-Jet(alpha)*(1-3*v))-Jet(d)*endpoint(x, j)
    conc = G(Jet(r*r), Jet(wband, 1), 0).q
    left = G(Jet(xband, 1), Jet(wband), 1).p
    right = G(Jet(xband, 1), Jet(wband), 0).p
    print("Local upper signs", conc.b/M, left.a/M, right.b/M)
    assert conc.b < 0 < left.a and right.b < 0


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    # Chain and reciprocal control with known second derivative.
    a = Jet(4, 1)
    test = a.sqrt()+1/a
    assert test.p.a <= 3*M//16 <= test.p.b and test.q.a <= 0 <= test.q.b
    assert max(magnitude(test.p-iv(Q(3, 16))), magnitude(test.q)) < Q("1e-32")
    box = contract()
    local(box)
    floor.prove(Q(".000001"), box)
    pad = Q("1e-12")
    for j, l, u, edge in [(Q(1, 3), ".36", ".506916", Q(".711981107398511806995616")**2),
                           (Q(0), ".506918", ".56", Q(".711981107398511806995615")**2)]:
        ceiling.prove(Q(l), Q(u), j, error=pad)
        a, b = sorted([Q(u if j else l), edge])
        for start, stop in [(0, Q(".18175")), (Q(".18185"), Q(1, 3))]:
            ceiling.prove(a, b, j, Q(start), stop, pad)


if __name__ == "__main__":
    main()
