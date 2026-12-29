"""Design fixed before looking at model errors."""
from collections import Counter
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-split-english"))
from design import prepared,admitted,edges,save
from moments import indices

LANGUAGE=np.array([1,1,2,2])/6


def cells(entries):
    # Retain each ID's full empirical distribution in memory.
    total=Counter()
    individuals={}
    for i,terms in entries.items():
        individuals[i]={v:k/len(terms) for v,k in Counter(terms).items()}
        total.update(individuals[i])
    return total,individuals


def dot(a,b):
    if len(a)>len(b):
        a,b=b,a
    return sum(x*b.get(v,0) for v,x in a.items())


def coincidence(x,y):
    sx,px=x
    sy,py=y
    shared=sorted(px.keys()&py.keys())
    denom=len(px)*len(py)-len(shared)
    assert denom>0
    val=(dot(sx,sy)-sum(dot(px[u],py[u]) for u in shared))/denom
    assert -1e-12<=val<=1+1e-12
    return val


def terms(group,ii,jj):
    q=[cells(a) for a in group]
    s=np.array([coincidence(x,x) for x in q])
    c=np.array([coincidence(q[i],q[j]) for i,j in zip(ii,jj)])
    return np.column_stack([(s[ii]+s[jj])/2,abs(s[ii]-s[jj]),c])


def target(group,ii,jj):
    ids=sorted(set.intersection(*(set(d) for d in group)))
    assert len(ids)==30 and all(len(d[u])==1 for d in group for u in ids)
    vocab=sorted({d[u][0] for d in group for u in ids})
    table={q:i for i,q in enumerate(vocab)}
    x=np.array([[table[d[u][0]] for u in ids] for d in group])
    r,s=indices(len(ids))
    a,b=x[ii],x[jj]
    B=.5*((a[:,r]==a[:,s]).astype(float)+(b[:,r]==b[:,s])
          -(a[:,r]==b[:,s])-(b[:,r]==a[:,s]))
    keep=[{u:d[u] for u in ids} for d in group]
    ref=terms(keep,ii,jj)
    np.testing.assert_allclose(ref[:,0]-ref[:,2],B.mean(axis=1),rtol=0,atol=1e-14)
    return B


def visual(x,y):
    c=(x+y)/2
    d=np.linalg.norm(x-y,axis=1)
    chroma=lambda z: np.linalg.norm(z[:,1:],axis=1)
    quad=np.column_stack([c[:,i]*c[:,j] for i in range(3) for j in range(i,3)])
    X=np.column_stack([d,d**2,c,quad,chroma(c),abs(x-y),abs(chroma(x)-chroma(y))])
    assert X.shape[1]==16
    hue=(np.arctan2(c[:,2],c[:,1])/(2*np.pi))%1
    return X,hue


def folds(ii,jj,hue,count=8,phase=0,kind="strict"):
    group=np.floor((count*hue+phase)%count).astype(int)
    if kind=="interleaved":
        group[np.argsort(hue,kind="stable")]=np.arange(len(hue))%count
    for j in range(count):
        test=group==j
        used=np.unique(np.r_[ii[test],jj[test]])
        train=~test if kind=="shared" else ~(np.isin(ii,used)|np.isin(jj,used))
        assert train.sum()>60 and test.sum()>0 and not (test&train).any()
        if kind!="shared":
            assert not set(used)&(set(ii[train])|set(jj[train]))
        yield j,train,test


def check():
    a={1:"aa",2:"ab",3:"c"}
    b={1:"aa",2:"c",4:"bb"}
    for p,q in [(a,a),(b,b),(a,b)]:
        probs=[sum(x==y for x in u for y in v)/(len(u)*len(v))
               for i,u in p.items() for j,v in q.items() if i!=j]
        assert abs(coincidence(cells(p),cells(q))-np.mean(probs))<1.e-13
    assert coincidence(cells({1:"bb",2:"aa"}),cells({1:"bb",2:"aa"}))==0
    assert coincidence(cells({1:"aa",2:"aa"}),cells({1:"aa",2:"aa"}))==1


def features(raw):
    check()
    groups,info,keys,coord,D,rank=prepared(raw)
    ii,jj=edges(rank,admitted(groups,10),10)
    assert len(ii)==1137 and len(set(ii)|set(jj))==339
    V,hue=visual(coord[ii],coord[jj])
    T=np.stack([terms(g,ii,jj) for g in groups[:4]],axis=1)
    F=T[:,:,:2].reshape(len(ii),-1)
    C=T[:,:,2]
    J=T[:,:,0]-C
    B=target(groups[4],ii,jj)
    return (np.array(keys)[ii],np.array(keys)[jj],hue,V,F,J,C,B)


def design(V,F,J,C,weights=LANGUAGE):
    z=np.column_stack((V,F))
    return {"intercept":V[:,:0],"V":V,"F":z,
            "P":np.column_stack((z,J@weights)),
            "equivalent":np.column_stack((z,C@weights))}
