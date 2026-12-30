"""Exact arithmetic only. Long-period mixtures and pairs with identical observables."""
from models import *
from cycles import edge_coefficients
import math
from collections import Counter
def word(t):
    s=[1]
    for x in t:s.append(s[-1] if x=='+' else -s[-1])
    assert s[-1]==1
    w=''.join('+' if x==1 else '-' for x in s[:-1])
    assert (w+w).find(w,1)==len(w)
    return w
def weights(t):
    cc=Counter()
    tt=t+t[:9]
    for i in range(len(t)):
        cc[sum((tt[i+k]=='-')<<k for k in range(10))]+=1
    return cc
def score(t,w,prod,sign):
    # P-H in units of 1e-22, then absolute safety radius.
    coeff=edge_coefficients(prod,w,sign)
    c=F(t.count('+')-t.count('-'),len(t))
    return sum(v*sum(F(k)*c**j for j,k in enumerate(coeff[z])) for z,v in weights(t).items())/len(t)
def run():
    p=read('uniform.json');fits=read('fits.json')
    base=['+','-','++--','-+','-----+++++','++-+--+-']
    # Common buffers close all interactions over windows of <=10 even across insertions.
    lo=sum(p[k] for k in ['rounding','tail','optimization'])
    hi=sum(p[k] for k in ['rounding','tail'])
    out={'unit':'1e-18','bridges':[],'two_phase':[]}
    for rep in (8,1024):
        seq=[''.join(s*(10+rep*c) for s,c in zip(base,mult)) for mult in [[3,3,2,2,0,0],[0,0,0,0,1,1]]]
        a,b=seq
        assert len(a)==len(b) and values(word(a))==values(word(b))
        diff=abs(score(a,fits['J'],p,1)-score(b,fits['J'],p,1))
        out['bridges'].append(dict(factor=rep,period=len(a),feature=[str(q) for q in values(word(a))],
                             gap_floor=math.floor((diff-lo-hi)/10**4),minimax_floor=math.floor((diff-lo-hi)/20000)))
    for key,k in [('J',59),('H',41)]:
        for n in (128,256,8192):
            a=n*k//128
            if (n-a)%2:a+=1
            t='+'*a+'-'*(n-a)
            word(t)
            # model minus the physical energy, which is no higher than the trial value
            v=score(t,fits[key],p,-1)
            out['two_phase'].append(dict(model=key,N=n,plus=a,minus=n-a,lower=math.floor((v-hi)/10000),
                                          upper=math.ceil((v+lo)/10000)))
    Path('obstructions.json').write_text(json.dumps(out,indent=2));print(out)
if __name__=='__main__':run()
