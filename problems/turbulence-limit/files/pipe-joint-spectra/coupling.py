"""Exact PSD coupling certificates for two real 2x2 matrix marginals.

All triplets (a,b,c) represent [[a,b],[b,c]]. The caller supplies integer
matrices with a common unit. No tolerance is used for positivity tests.
"""
from dataclasses import dataclass
from fractions import Fraction as F
import math

J = 1 << 46


def det(m):
    a,b,c = m
    return a*c - b*b


def psd(m):
    return m[0] >= 0 and m[2] >= 0 and det(m) >= 0


def total(ms):
    return tuple(map(sum, zip(*ms)))


def combine(a, P, b, Q):
    return (a*P[0]+b*Q[0], a*P[1]+b*Q[1], a*P[2]+b*Q[2])


def floor_min(P, T):
    """Largest integer f for which J P - f T is PSD, for T positive definite."""
    a,b,c = P
    r,s,z = T
    h = a*z+c*r-2*b*s
    d = det(T)
    disc = h*h-4*d*det(P)
    q = J*J*disc
    root = math.isqrt(q)
    return (J*h-root-int(root*root != q))//(2*d)


def common_mass(ms, T):
    # Avoid any use of the zero bin in this shared part.
    return sum(floor_min(m,T) for m in ms[1:])


def offer(m,T):
    """One possible split into two rank-one parts, in units of 1/J.

    L=(det(T)/z,0,0); K=(s*s/z,s,z). In the basis where they are the
    two coordinate projectors, subtract on the larger diagonal until
    either the diagonals are equal or the determinant reaches zero.
    """
    a,b,c = m
    r,s,z = T
    d = det(T)
    e = a*z*z - 2*b*s*z + c*s*s
    diff = e - c*d
    if diff > 0 and c > 0:
        return min(J*diff//(z*d), J*det(m)*z//(d*c)), 0
    if diff < 0 and e > 0:
        return 0, min(-J*diff//(z*d), J*det(m)*z//e)
    return 0,0


def scaled(xs, target):
    """Integer increments of a rescaled cumulative mass."""
    acc = before = 0
    out = []
    summ = sum(xs)
    assert 0 < target <= summ
    for x in xs:
        acc += target*x
        now = acc//summ
        out.append(now-before)
        assert 0 <= now-before <= x
        before = now
    assert sum(out)==target
    return out


@dataclass
class Part:
    plus: list
    minus: list
    residual: list
    coeff: list
    mass: int


@dataclass
class Coupling:
    T: tuple
    L: tuple
    K: tuple
    g: int
    left: Part
    right: Part
    before: int

    def cell(self,i,j):
        """Return a joint triplet in the caller's unit, using exact fractions."""
        r,s,z = self.T
        left, right = self.left, self.right
        alpha = F(left.coeff[i],left.mass)
        beta = F(right.coeff[j],right.mass)
        p = left.residual[i]
        q = right.residual[j]
        u = F(left.plus[i]*right.plus[j], self.g) if self.g else F(0)
        v = F(left.minus[i]*right.minus[j], self.g) if self.g else F(0)
        rem = (J-self.g)*z
        return tuple((u*self.L[d]+v*self.K[d]+beta*p[d]+alpha*q[d]
                      -alpha*beta*rem*self.T[d])/(J*z) for d in range(3))


def construct(A,B):
    T = total(A)
    assert T==total(B) and psd(T) and det(T)>0
    r,s,z = T
    assert all(psd(m) for m in A) and all(psd(m) for m in B)
    # Store z times the two rank-one matrices for integer arithmetic.
    L, K = (det(T),0,0), (s*s,s*z,z*z)
    assert det(L)==det(K)==0 and combine(1,L,1,K)==(r*z,s*z,z*z)
    before = common_mass(A,T)+common_mass(B,T)

    def resources(ms):
        return list(zip(*([(0,0)]+[offer(m,T) for m in ms[1:]])))
    left, right = resources(A), resources(B)
    g = min(sum(v) for v in left+right)*4//5
    assert 0<=g<J
    Tstar = tuple((J-g)*z*t for t in T)

    def split(ms, amounts):
        # Each residual matrix and its total are stored times J*z.
        u,v = [scaled(t,g) if g else [0]*len(t) for t in amounts]
        coeff, residual = [], []
        for i,(m,x,y) in enumerate(zip(ms,u,v)):
            p = combine(J*z,m,-1,combine(x,L,y,K))
            assert psd(p)
            f = floor_min(p,Tstar) if i else 0
            assert f>=0 and psd(combine(J,p,-f,Tstar))
            residual.append(p)
            coeff.append(f)
        assert total(residual)==Tstar
        assert sum(u)==sum(v)==g and u[0]==v[0]==coeff[0]==0
        return Part(u,v,residual,coeff,sum(coeff))
    P,Q = split(A,left), split(B,right)
    if min(P.mass,Q.mass)<=0 or P.mass+Q.mass<J:
        return None
    answer = Coupling(T,L,K,g,P,Q,before)
    assert answer.cell(0,0)==(0,0,0)
    return answer


def scalar(ms, ns):
    """Feasibility condition for an independent scalar with zero corner."""
    assert min(ms)>=0 and min(ns)>=0 and sum(ms)==sum(ns)
    z = sum(ms)
    return z>max(ms[0],ns[0]) and z>=ms[0]+ns[0]


def verify_small(model,A,B):
    """Exhaustively check every cell of a small example."""
    grid = [[model.cell(i,j) for j in range(len(B))] for i in range(len(A))]
    assert all(psd(m) for row in grid for m in row)
    assert [total(row) for row in grid]==A
    assert [total(col) for col in zip(*grid)]==B


def tests():
    # A rank-one obstruction: no joint cell can be supported on both axes.
    q = [(0,0,0),(2,0,0),(0,0,2)]
    r = [(0,0,0),(1,1,1),(1,-1,1)]
    assert construct(q,r) is None
    # Aligned rank-one outcomes really can be coupled. The sufficient
    # algorithm can still fail (with no full-rank residual shared).
    assert construct(q,q) is None
    assert not scalar([8,2],[5,5]) and scalar([2,8],[3,7])
    assert floor_min((5,0,6),(12,0,12))==5*J//12
    # Different rank proportions, asymmetric zero modes and a nonzero cross.
    a = [(1,1,2),(37,1,14),(14,4,36),(28,9,28)]
    b = [(1,0,1),(43,4,13),(12,4,43),(24,7,23)]
    assert total(a)==total(b)
    m = construct(a,b)
    assert m and m.g>0
    verify_small(m,a,b)


if __name__=="__main__":
    tests()
