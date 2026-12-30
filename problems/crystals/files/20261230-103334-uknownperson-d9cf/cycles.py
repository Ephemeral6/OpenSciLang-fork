"""de Bruijn Bellman certificates. Floating LP only proposes potentials; verification uses integers."""
import math,sys,json,gzip
from pathlib import Path
from models import read,sha
from fractions import Fraction as F
W=10
B=2**W
grid=64 # denominator, -1 to +1
def edge_coefficients(params,law,sign):
    # gap = physical energy - prediction
    data=[[0]*B for _ in range(7)]
    for j,m,v in params['energy']:data[j][m]+=sign*v
    for (j,m),v in zip([(0,0),(1,0),(0,3),(0,7),(2,0),(0,5),(0,9)],law['weights']):
        data[j][m]-=sign*v*10**10
    for a in data:
        step=1
        while step<B:
            for i in range(B):
                if i&step==0:
                    x,y=a[i],a[i+step]
                    a[i]=x+y;a[i+step]=x-y
            step*=2
    return list(zip(*data))
def evaluate(data,k):
    powers=[k**j*grid**(6-j) for j in range(7)]
    return [sum(c*p for c,p in zip(row,powers)) for row in data]
def lp_matrix():
    import numpy as np
    from scipy.sparse import coo_matrix
    n=B//2; ids=np.arange(B)
    # -b + lambda*(t-c) + pot[src] - pot[dest] <= -f. Use v=b+lambda*c.
    mat=coo_matrix((np.r_[-np.ones(B),1-2*(ids%2),np.ones(B),-np.ones(B)],
                    (np.tile(ids,4),np.r_[np.zeros(B,int),np.ones(B,int),2+(ids%(n)),2+(ids>>1)])),shape=(B,n+2)).tocsr()
    return mat
def generate(keys,params,fits):
    from scipy.optimize import linprog
    import numpy as np
    mat=lp_matrix()
    target=Path('dual.json.gz')
    result=json.load(gzip.open(target,'rt')) if target.exists() else {}
    for name in keys:
        for sign in [1,-1]:
            data=edge_coefficients(params,fits[name],sign)
            key=name+str(sign)
            potentials=[]
            for k in range(-grid,grid+1):
                f=np.array([x/(grid**6*10**10) for x in evaluate(data,k)])
                sol=linprog([1,-k/grid]+[0]*(B//2),mat,-f,bounds=[(None,None),(-5000,5000),(0,0)]+[(None,None)]*(B//2-1),method='highs')
                assert sol.success,(key,k,sol.message)
                potentials.append([int(round(x*10**10)) for x in sol.x[1:]])
            result[key]=potentials
            print(key,'proposed',flush=True)
            with gzip.open(target,'wt') as f:json.dump(result,f,separators=(',',':'))
    return result

def check(key,sign,params,law,witness):
    data=edge_coefficients(params,law,sign)
    # for q=edge poly + lambda(c)(t-c)+pot0(c)-pot1(c),
    # q - chord(q) <= t(1-t) [ .5 * h^2 max(-p'') + h deltaLambda ]
    curv=max(max(0,-2*r[2]+sum(j*(j-1)*abs(r[j]) for j in range(3,7))) for r in data)
    assert len(witness)==2*grid+1
    vals=[]
    for k,vec in zip(range(-grid,grid+1),witness):
        assert len(vec)==1+B//2 and all(type(x)==int for x in vec)
        l=vec[0];z=vec[1:]
        num=max(y+grid**5*l*((1-2*(i%2))*grid-k)+grid**6*(z[i%(B//2)]-z[i>>1])
                 for i,y in enumerate(evaluate(data,k)))
        vals.append(F(num,grid**6))
    upper=[]
    for i in range(2*grid):
        d=witness[i+1][0]-witness[i][0]
        a,b=vals[i:i+2];K=F(curv,2*grid**2)+F(d,grid)
        t=F(0) if K<=0 else min(F(1),max(F(0),(b-a+K)/(2*K)))
        upper.append(max(a,b,a+(b-a)*t+t*(1-t)*K))
    final=max(upper)
    uncertainty=params['rounding']+params['tail']+(params['optimization'] if sign<0 else 0)
    return dict(raw=math.ceil(final),interval_index=upper.index(final)-grid,extra=uncertainty,
                upper=math.ceil(final)+uncertainty)
def main():
    params=read('uniform.json');laws=read('fits.json')
    if Path('proposal.json').exists():laws['R']=read('proposal.json')['R']
    if len(sys.argv)>1:generate(sys.argv[1:],params,laws)
    d=json.load(gzip.open('dual.json.gz','rt'))
    report={}
    for k in laws:
        if k+'1' not in d or k+'-1' not in d:continue
        out=[check(k,s,params,laws[k],d[k+str(s)]) for s in [1,-1]]
        report[k]=dict(positive=out[0],negative=out[1],max_bound=max(x['upper'] for x in out))
        print(k,out,report[k]['max_bound']/1e10,flush=True)
    Path('cycle_bounds.json').write_text(json.dumps(dict(unit='1e-22',models=report),indent=2))
if __name__=='__main__':main()
