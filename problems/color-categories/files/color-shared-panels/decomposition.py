"""Exact conditional covariances and joint orthogonal projection on disjoint panels."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


def choose(a,b):
    return comb(a,b) if 0<=b<=a else 0


@lru_cache(None)
def eigenvalues(n,k,j,h):
    # For a fixed h-set H with |H intersect R| = t, sum M_j(R,T)
    # over all T containing H. Take the top binomial-basis coefficient.
    def value(t):
        return sum(choose(t,l)*choose(k-t,j-l)*choose(n-h-j+l,k-h-j+l)
                   for l in range(j+1))
    val=sum((-1)**(h-t)*comb(h,t)*value(t) for t in range(h+1))
    assert val==choose(k-h,j-h)*choose(n-j-h,k-j)
    return val


def levels(n,k,grams):
    # Input M_j products of panel counts. Output inner products of rates
    # projected to degree h, with uniform inner product on k-subsets.
    assert n>=2*k and len(grams)==k+1
    m=comb(n,k)
    b=comb(n-k,k)
    assert n>=2*k and b>=1
    tables=[]
    for j in range(k+1):
        table={}
        coeff=[eigenvalues(n,k,j,h) for h in range(j+1)]
        for u in range(4):
            for v in range(u,4):
                a=F(int(grams[j][u][v]),m*b*b)
                rest=sum(x*tables[h][u,v] for h,x in enumerate(coeff[:-1]))
                z=(a-rest)/coeff[-1]
                table[u,v]=table[v,u]=z
        for u in range(4):
            assert table[u,u]>=0
            for v in range(4):
                assert table[u,v]**2<=table[u,u]*table[v,v]
        tables.append(table)
    return tables


def projection(n,k,ne,nu,both,grams):
    m=comb(n,k)
    b=comb(n-k,k)
    d=m*b
    assert 0<=both<=min(ne,nu) and ne+nu-both<=d
    pe,pu,p=F(ne,d),F(nu,d),F(both,d)
    mu=(pe,pu,pe,pu)
    tab=levels(n,k,grams)
    for i in range(4):
        for j in range(4):
            assert tab[0][i,j]==mu[i]*mu[j]
    pieces=[]
    for h,t in enumerate(tab[1:],1):
        lam=F((-1)**h*comb(n-k-h,k-h),b)
        def proj(i,j):
            train=t[i,j]
            test=t[i+2,j+2]
            cross=t[i,j+2]+t[i+2,j]
            if n==2*k:
                assert train==test and cross==2*lam*train
                return train
            return (train+test-lam*cross)/(1-lam**2)
        q=dict(h=h,lam=lam,train=t[0,1],test=t[2,3],opposite=t[0,3]+t[1,2],
               projected=proj(0,1),variance_e=proj(0,0),variance_u=proj(1,1))
        assert proj(0,1)**2<=proj(0,0)*proj(1,1)
        for i in (0,1):
            assert proj(i,i)>=max(t[i,i],t[i+2,i+2])
        pieces.append(q)
    def total(name):
        return sum(x[name] for x in pieces)
    ct,cv,cp=map(total,["train","test","projected"])
    assert ct==F(int(grams[k][0][1]),m*b*b)-pe*pu
    assert cv==F(int(grams[k][2][3]),m*b*b)-pe*pu
    c=p-pe*pu
    ve=pe*(1-pe)-total("variance_e")
    vu=pu*(1-pu)-total("variance_u")
    assert ve>=0 and vu>=0 and (c-cp)**2<=ve*vu
    if n==2*k:
        assert ct==cv==cp==c and ve==vu==0
    return dict(edge=pe,ring=pu,independent=pe*pu,shared_train=ct+pe*pu,
                shared_test=cv+pe*pu,joint=p,cov=c,train=ct,test=cv,
                difference=ct-cv,second_test=c-ct,second_train=c-cv,
                raw_remainder=c-ct-cv,projected=cp,singleton=pieces[0]["projected"],
                higher=cp-pieces[0]["projected"],residual=c-cp,
                unique_train=cp-cv,unique_test=cp-ct,
                var_edge=pe*(1-pe),var_ring=pu*(1-pu),
                res_var_edge=ve,res_var_ring=vu),pieces
