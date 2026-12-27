"""m=2, n=2 near q=-1/2: substitution x = y^s with s = 1/(2q+1) removes the x^(2q) singularity.
Integrand symmetric under x<->1-x, so integrate [0,1/2] and double."""
import mpmath as mp
import tsallis_check as t
mp.mp.dps=40
for qq in ['-0.3','-0.45','-0.49']:
    q=mp.mpf(qq); p=t.m2_density(2); s=1/(2*q+1)
    def f(k):
        return lambda y: 2*p(y**s)*(t.T_of([y**s,1-y**s],q)**k if k else 1)*s*y**(s-1)
    top=(mp.mpf(1)/2)**(1/s)
    r=[mp.quad(f(k),[0,top/100,top/10,top]) for k in (0,1,2)]
    Vp=t.moments_from_paper(2,2,q)[2]
    print(f"m=n=2 q={qq} s={mp.nstr(s,4)}: norm={mp.nstr(r[0],18)} V_int={mp.nstr(r[2]-r[1]**2,18)} V_paper={mp.nstr(Vp,18)} rel={mp.nstr(abs(r[2]-r[1]**2-Vp)/Vp,3)}")
