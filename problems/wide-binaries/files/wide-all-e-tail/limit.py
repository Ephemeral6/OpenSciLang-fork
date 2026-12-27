"""Lower comparison: limit through e<1, no active outer cut in the limit."""
from fractions import Fraction as F
from math import isqrt
from enclose import Q,CRIT,cosine,icbrt


def bounds(n=65536):
    # Factor R increases with E, the successful direction fraction decreases.
    low=high=0
    for k in range(n):
        a=cosine(k+1,n)[0]
        b=cosine(k,n)[1]
        if b<=CRIT:
            break
        def floor_scaled(c):
            return icbrt(Q**3*(36*Q)**2//(25*(Q+c))**2)
        p1=isqrt(Q*max(0,Q-floor_scaled(a)-1))
        p2=isqrt(Q*(Q-floor_scaled(b)))+1
        low+=(Q-b)*p1
        high+=(Q-a)*p2
    den=2*n*Q**2
    return F(low,den),F(high,den)


if __name__=="__main__":
    a,b=bounds()
    assert F(1898,100000)<a<=b<F(19,1000)
    print("radial limit:",a,b,float(a),float(b))
    B=F(97,5000)
    obs=F(147,4762)
    kappa=obs*(1-B)/(B*(1-obs))
    print("benchmark odds multiplier",kappa,float(kappa))
