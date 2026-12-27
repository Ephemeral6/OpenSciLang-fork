"""Quantize an LP solution. Only p1.json matters for checking the resulting proof."""
from pathlib import Path
import json
from fractions import Fraction as Q
import sys
def make(src='lp-12-384.json',scale=Q('0.999925'),L=256):
    v=json.loads(Path(src).read_text()); q=1<<30
    N=v['N'];m=v['m']; h=Q(v['r0'])/m; H=Q(6,N); c=h/H
    assert H*q%(2*L)==0
    D=round(Q(str(v['D']))*scale*q*c**3)
    A=round(Q(str(v['w']))*scale*q/(m*H))
    # Carry the residue forward so all prefixes of the sine weights are accurate.
    residual=0; blocks=[]
    for T in v['T']:
        x=Q(str(T))*scale*q*H*c*c/L+residual
        blocks.append(round(x))
        residual=x-blocks[-1]
    return dict(q=q,c=str(c),D=D,m=m,A=A,L=L,blocks=blocks)
if __name__=='__main__':
    p=make()
    Path('p1.json').write_text(json.dumps(p,indent=1)+'\n')
    print({k:v for k,v in p.items() if k!='blocks'},len(p['blocks']),sum(x>0 for x in p['blocks']))
