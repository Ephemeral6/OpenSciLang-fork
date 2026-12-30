"""Follow a question proposed in the free reviews. See borrow.zh.md.
The two predictors must be read and verified first."""
import sys,itertools
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from produce import world,save
import experiment as E

def ids(x):
    out=[]
    for key in np.unique(x[:,2:],axis=0):
        i=np.flatnonzero((x[:,2:]==key).all(axis=1))
        if len(i)==3:
            tri=i[np.argsort(x[i,0])]
            assert np.min(np.diff(x[tri,0]))>0
            out.append(list(map(int,tri)))
    return out

def study(label):
    x,y,judge=world(label)
    tri=ids(x)
    pair=[]
    for a,b,c in [(23,43,28),(2,13,25)]:
        q=tri.index([a-1,b-1,c-1])
        pair.append(q)
    mids=np.array([i[1] for i in tri])
    fit=np.stack([y[a]+np.log(x[b,0]/x[a,0])/np.log(x[c,0]/x[a,0])*(y[c]-y[a]) for a,b,c in tri])
    codes=[E.get_code("L21_model"+str(u)+".py")["build"] for u in (1,2)]
    groups=[dict(rows=[i+1 for i in a],key=x[a[0],2:].tolist(),previously_complete=max(a)<43) for a in tri]
    def perform(delete):
        total=len(tri)
        memo={}
        def run(subset):
            key=tuple(sorted(set(subset)))
            if key not in memo:
                target=mids[list(key)]
                if delete:
                    on=~np.isin(np.arange(len(x)),target)
                    pred=np.stack([E.responses(f(x[on].copy(),y[on].copy())[0],x[target]) for f in codes])
                else:
                    new=y.copy()
                    new[target]=fit[list(key)]
                    pred=judge(new,x[target])
                diff=pred-y[target]
                assert diff.shape==(2,len(key),8) and np.isfinite(diff).all()
                full=(diff**2).sum(axis=2)
                height=8*diff.mean(axis=2)**2
                shape=((diff-diff.mean(axis=2,keepdims=True))**2).sum(axis=2)
                assert np.max(abs(full-height-shape))<1e-12
                memo[key]={i:np.array([full[:,j],height[:,j],shape[:,j]]) for j,i in enumerate(key)}
            return memo[key]
        solo=np.stack([run([i])[i] for i in range(total)])
        gain=solo[:,:,0]-solo[:,:,1]
        G=gain.sum(axis=0)
        allpairs=[]
        for i,j in itertools.combinations(range(total),2):
            both=run([i,j])
            val=both[i]+both[j]
            contribution=gain[i]+gain[j]-(val[:,0]-val[:,1])
            allpairs.append(dict(pair=[i,j],joint=val.tolist(),C=contribution.tolist()))
        match=next(v for v in allpairs if v["pair"]==sorted(pair))
        c=match["C"][0]
        rest=[i for i in range(total) if i not in pair]
        H=sum(run([i]+pair)[i] for i in rest)
        h=H[:,0]-H[:,1]
        previous=np.array([row["previously_complete"] for row in groups])
        return dict(solo=solo.tolist(),gain=gain.tolist(),all_pairs=allpairs,
             G=G.tolist(),C=match["C"],H=h.tolist(),pair_rank=1+sum(m["C"][0]>c+1e-12 for m in allpairs),
             if_positive_share=c/G[0] if G[0]>0 else None,
             passed=bool(G[0]>0 and c>=G[0]/2 and h[0]<G[0]/2 and G[1]>=G[0]/2),
             first=gain[previous].sum(0).tolist(),later=gain[~previous].sum(0).tolist(),
             more_accurate=int((gain[:,0]>1.e-10).sum()))
    return dict(panels=groups,pair=pair,interpolate=perform(False),delete=perform(True))
if __name__=="__main__":
    assert Path("host-J1-r3.json").exists()
    result={k:study(k) for k in ("P","Q")}
    for k,a in result.items():
        print(k,"n",len(a["panels"]),"indices",a["pair"])
        for kind in ("interpolate","delete"):
            r=a[kind]
            print(kind,{m:r[m] for m in ("G","C","H","first","later","pair_rank","passed","more_accurate")})
    save("borrowing.json",result)
