"""Finite-e enclosures for the two square-lattice LSWT loss integrals."""
from functools import lru_cache
from flint import acb, arb as R, ctx
from moments import d, gram


def rat(t):
    return R(t.numerator)/t.denominator


def real(z):
    assert z.imag.contains(0) and z.real.is_finite()
    return z.real


def axes(e, k):
    """M(i,0) and M(0,j); extra final row simplifies indexing."""
    a, m = e*e, 1-e*e
    b = real(acb.elliptic_rf(0, a, 1))
    integrals = [b, b-real(acb.elliptic_rd(0, a, 1))/3]
    for n in range(1, k):
        integrals.append((2*n*(m-a)*integrals[n]+(2*n-1)*a*integrals[n-1])/((2*n+1)*m))
    right = [(1+e)*b/2]
    for n in range(k):
        right.append(e*(integrals[n]-right[n])/(1-e))
    left = [(1+e)*v-w for v, w in zip(integrals, right)]
    return left, right


def rectangle(e, k):
    """0 <= i < k, 0 <= j <= k mixed moments."""
    left, right = axes(e, k)
    factor = e*e/(1-e*e)
    table = [right]
    for i in range(1, k):
        prev = table[-1]
        row = [left[i]]
        for j in range(1, k+1):
            row.append(factor*(prev[j-1]-row[j-1]-prev[j]))
        table.append(row)
    return table


@lru_cache(None)
def weights(prec, k, q, order, side):
    assert ctx.prec == prec
    pi2 = R.pi()**2
    def value(x, y):
        a, b = gram(k, x, y, side)
        z = rat(a)+rat(b)*pi2
        if not z > 0:
            raise ArithmeticError("Increase working precision for tail moments")
        return z
    return [[[value(p+a, p+t-a)*(1 if 2*a == t else 2)
              for a in range(t//2+1)] for t in range(order+1)] for p in range(q)]


def coefficients(e, p, order, side):
    """Unsigned Taylor coefficients of H (side 1) or G (side 0)."""
    c = [R(1)]
    v = s = R(1)
    for l in range(1, order+1):
        v = v*(2*p+2*l-1)*e*e/(2*l)
        s = v+e*s
        c.append(s if side else e*v+(1-e)*s)
    return c


def strip(e, k, q, order, side):
    result = R(0)
    for p, rows in enumerate(weights(ctx.prec, k, q, order, side)):
        c = coefficients(e, p, order, side)
        s = R(0)
        for t, row in enumerate(rows):
            term = sum(u*c[a]*c[t-a] for a, u in enumerate(row))
            old = s
            s = s-term if t % 2 else s+term
        # Full integral is between orders order-1 and order, even when
        # individual Taylor series do not converge on the entire half-line.
        factor = rat(d(p)) * e**(4*p+2*side)
        if side or p == 0:
            result += factor*old.union(s)
        else:
            result -= factor*old.union(s)/(2*p-1)
    return result


def neel(e, k=32, q=6, order=12, components=False):
    assert 0 < e <= R(1)/2 and q >= 1 and order >= 1 and k >= order+q
    table = rectangle(e, k)
    w = [rat(d(n)) for n in range(k+1)]
    f = [w[j]/(2*j-1) for j in range(1, k+1)]
    finite = sum(w[i]*(row[0]**2-sum(t*x*x for t, x in zip(f, row[1:])))
                 for i, row in enumerate(table))
    row_tail = strip(e, k, q, order, 0)
    col_tail = strip(e, k, q, order, 1)
    pi2 = R.pi()**2
    corner = (e/(1+e))**(4*q)*(table[0][0]**2+pi2/8)
    answer = 2*(finite+row_tail-col_tail-R(0).union(corner))/pi2-R(1)/2
    assert answer.is_finite()
    if components:
        return answer, finite, row_tail, col_tail, corner
    return answer


@lru_cache(None)
def gamma_constants(prec):
    assert ctx.prec == prec
    pi = R.pi()
    return (R(1)/4).gamma()**4/(8*pi), 2*(R(3)/4).gamma()**4/pi


def stripe(e, terms=10, components=False):
    assert 0 < e <= R(1)/2 and terms >= 1
    pi = R.pi()
    z = e/(1+e)
    l = z.sqrt()
    L = (4/z).log()
    P, M = gamma_constants(ctx.prec)
    pos, neg = M, P/9
    s, shift, power = R(0), R(0), R(1)
    for j in range(terms):
        block = (pi/2)*rat(d(j))**2*(L-shift)+l*(pos-z*neg)
        s += power*block
        power *= z*z
        shift += R(1)/((2*j+1)*(j+1))
        pos = pos*(4*j+3)**2/(4*j+5)**2
        neg = neg*(4*j+5)**2/(4*j+7)**2
    # The log part is positive. Bound its geometric tail from above,
    # together with the positive odd powers. Subtract only negative ones below.
    lower = -l*z*neg*power/(1-z*z)
    upper = ((pi/2)*rat(d(terms))**2*L+l*pos)*power/(1-z*z)
    answer = (l*P+(1-z)*(s+lower.union(upper)))/pi**2-R(1)/2
    assert answer.is_finite()
    if components:
        return answer, s, lower, upper
    return answer
