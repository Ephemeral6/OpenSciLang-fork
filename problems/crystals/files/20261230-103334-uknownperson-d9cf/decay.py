"""Uniform decay envelope for the actual clamped Hessian, not only the reference kernel."""
import certify as c
from certify import R,upper,lower,show
from pathlib import Path
import json
def compute(T):
    b=c.stiffness(T)
    assert R(b['uu_min'])>R('12.12') and R(b['uz_max'])<42 and R(b['zz_min'])>210
    assert R(b['shear_min'])>169 and R(b['coupling_max'])<57 and R(b['slip_min'])>45
    A=R(0);Q=R(0)
    for m in range(1,c.M+1):
        vals=[]
        for r in ([1] if m==1 else [0,1]):
            t={p:T[m,r,p]*((c.Z/c.hi)**(2*p)).union((c.Z/c.lo)**(2*p)) for p in [4,5,7,8]}
            def dd(p):return -2*p*t[p+1]+4*p*(p+1)*(m*c.zz)**2*t[p+2]
            vals.append(c.u*c.u*dd(6)-2*c.u*dd(3))
        if m==1:
            D=lower(vals[0]);continue
        x=max(upper(abs(v)) for v in vals)
        A=max(A,upper(m**6*x))
        Q+=m*m*x
    # T_{p+1} <= (1+tiny)*c(p+1)*(m lo)^(-2p) for m>M
    far=sum(w*2*p*(2*p+3)*(1+c.tiny)*c.c(p+1)*c.lo**(-2*p)*R(c.M+1)**(6-2*p)
            for p,w in [(3,2*c.Uhi),(6,c.Uhi**2)])
    Q+=far*c.sumtail(4)
    A=max(A,upper(far))
    rho=Q/D
    assert rho<R('.12') and D-Q>210
    C=R('1.25')*A/D**2*(1+26*rho+66*rho**2+26*rho**3+rho**4)/(1-rho)**6
    schur=R('12.12')-R(42)**2/210
    rank=(R(42)/210)**2/schur
    result=dict(D=show(D),Q=show(Q),A=show(A),rho=show(rho),K=show(C),Schur=show(schur),rank=show(rank))
    print(result,flush=True)
    Path('decay.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':compute(c.precompute())
