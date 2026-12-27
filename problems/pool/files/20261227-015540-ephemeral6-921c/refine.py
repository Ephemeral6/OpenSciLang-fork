"""Refined quadrature for the two weakest positive controls: smooth endpoint maps."""
import mpmath as mp
import tsallis_check as t
G=mp.gamma
def phi(a,s=4):   # [0,1]->[0,1], vanishes like a^s at both ends
    return a**s/(a**s+(1-a)**s)
def dphi(a,s=4):
    A=a**s; B=(1-a)**s
    return s*(a**(s-1)*B+A*(1-a)**(s-1))/(A+B)**2
def safeT(ls,q,k):
    if any(l<=0 for l in ls): return mp.mpf(0)
    return t.T_of(ls,q)**k if k else mp.mpf(1)
mp.mp.dps=30
for n,qq in [(2,'-0.45'),(2,'-0.49')]:
    q=mp.mpf(qq); p=t.m2_density(n)
    f=lambda k:(lambda a: p(phi(a,8))*safeT([phi(a,8),1-phi(a,8)],q,k)*dphi(a,8))
    r=[mp.quad(f(k),[0,mp.mpf(1)/2,1]) for k in (0,1,2)]
    Vp=t.moments_from_paper(2,n,q)[2]
    print(f"m=2 n={n} q={qq} smooth-map norm={mp.nstr(r[0],15)} V_int={mp.nstr(r[2]-r[1]**2,15)} V_paper={mp.nstr(Vp,15)} rel={mp.nstr(abs(r[2]-r[1]**2-Vp)/Vp,3)}")
mp.mp.dps=20
for n,qq in [(3,'-0.3'),(4,'-0.75')]:
    q=mp.mpf(qq)
    c=1
    for i in range(1,4): c*=mp.factorial(n-i)*mp.factorial(i-1)
    C=G(3*n)/c/6
    def g(k):
        def f(a,b):
            u,v=phi(a),phi(b)
            l=(u,(1-u)*v,(1-u)*(1-v))
            d=C*((l[0]-l[1])*(l[0]-l[2])*(l[1]-l[2]))**2*(l[0]*l[1]*l[2])**(n-3)*(1-u)*dphi(a)*dphi(b)
            return d*safeT(l,q,k)
        return f
    r=[mp.quad(g(k),[0,0.5,1],[0,0.5,1]) for k in (0,1,2)]
    Vp=t.moments_from_paper(3,n,q)[2]
    print(f"m=3 n={n} q={qq} smooth-map norm={mp.nstr(r[0],15)} V_int={mp.nstr(r[2]-r[1]**2,14)} V_paper={mp.nstr(Vp,14)} rel={mp.nstr(abs(r[2]-r[1]**2-Vp)/Vp,3)}")
