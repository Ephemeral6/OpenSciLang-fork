"""Evaluators only receive positions (angstrom). No comments, tags or sample identity."""
from common import *
feat=['tip','ice','v05','r6','r12','neighbors','saturation','field','field_axial','field_parallel2','short_h','bond_tail','short_hh','local_variance']
def project(x):
    O=x[:,0];v=x[:,1:]-O[:,None]
    v=v/np.linalg.norm(v,axis=-1)[:,:,None]
    axis=v.sum(axis=1);axis/=np.linalg.norm(axis,axis=1)[:,None]
    X=v[:,0]-v[:,1];X/=np.linalg.norm(X,axis=1)[:,None]
    h=O[:,None]+.9572*(math.cos(math.radians(52.26))*axis[:,None]+math.sin(math.radians(52.26))*np.array([1.,-1.])[None,:,None]*X[:,None])
    return O,h,axis
def desc(x,keys=feat):
    n=len(x);keys=set(keys);O=x[:,0];i,j=np.triu_indices(n,1)
    vec=O[i]-O[j]
    dot=lambda y:np.einsum('ij,ij->i',y,y)
    d2=dot(vec);r6=d2**-3
    out={'r6':float(r6.sum()),'r12':float(r6@r6)}
    if keys.intersection(['neighbors','saturation','local_variance']):
        W=np.exp(-((np.sqrt(d2)-2.80)/.27)**2)
        s=np.bincount(i,W,minlength=n)+np.bincount(j,W,minlength=n)
        out.update(neighbors=W.sum(),saturation=(s*s).sum(),local_variance=np.var(s)*n)
    if keys<=out.keys():return {k:out[k] for k in keys}
    O,h,axis=project(x)
    if keys.intersection(['tip','ice','v05']):
        # Independent vectorized three-charge calculation. Constants as in ice/water.py
        for key,(q,d,a,c) in zip(['tip','v05','ice'],water.MODELS.values()):
            if key not in keys:continue
            points=[h[:,0],h[:,1],O+d*axis]
            Q=[1.,1.,-2.]
            value=a*out['r12']-c*out['r6']
            total=0
            for k,U in enumerate(points):
                for l,V in enumerate(points):total+=Q[k]*Q[l]*np.sum(1/np.sqrt(dot(U[i]-V[j])))
            out[key]=value+1389.3526*q*q*total
    if keys.intersection(['field','field_axial','field_parallel2']):
        # External fixed-charge field at each oxygen. q=1, no unit conversion, fixed d=0.15.
        field=np.zeros_like(O)
        for atoms,scale in [(h[:,0],1.),(h[:,1],1.),(O+.15*axis,-2.)]:
            v=O[:,None,:]-atoms[None,:,:]
            r=np.einsum('ijk,ijk->ij',v,v);np.fill_diagonal(r,np.inf)
            field+=scale*np.einsum('ij,ijk->ik',r**-1.5,v)
        proj=np.einsum('ij,ij->i',field,axis)
        out.update(field=dot(field).sum(),field_axial=proj.sum(),field_parallel2=proj@proj)
    if keys.intersection(['short_h','bond_tail']):
        r=np.concatenate([np.sqrt(dot(h[u,l]-O[v])) for u,v in [(i,j),(j,i)] for l in (0,1)])
        out.update(short_h=np.exp(-4*(r-1.9)).sum(),bond_tail=np.exp(-1.8*(r-1.9)).sum())
    if 'short_hh' in keys:
        out['short_hh']=sum(np.exp(-3*(np.sqrt(dot(h[i,k]-h[j,l]))-2.4)).sum() for k in (0,1) for l in (0,1))
    return {k:float(out[k]) for k in keys}
def score(x,rule):
    keys=list(rule['terms'])
    v=desc(x,keys)
    return sum(v[k]*rule['terms'][k] for k in keys)
def encode(terms):
    import struct,hashlib
    vals=sorted(((feat.index(k),int(round(v*1e8))) for k,v in terms.items()))
    packed=bytes([len(vals)])+b''.join(struct.pack('>Bq',i,w) for i,w in vals)
    return dict(terms={feat[i]:w/1e8 for i,w in vals},bytes=len(packed),law_sha256=hashlib.sha256(packed).hexdigest())
def train():
    import itertools
    data=[r for r in rows('catalog.csv') if r['split']=='train']
    lab={r['id']:float(r['energy']) for r in rows('train_labels.csv')}
    features=[desc(coord(r['id'])) for r in data]
    y=np.array([lab[r['id']] for r in data])
    X=np.array([[p[k] for k in feat] for p in features])
    g=np.array([int(r['N']) for r in data]);groups=np.unique(g)
    assert list(groups)==[90,150]
    for n in groups:
        y[g==n]-=y[g==n].mean()
        X[g==n]-=X[g==n].mean(axis=0)
    def fit(a,b):
        scale=np.sqrt(np.mean(a*a,axis=0))
        w=a/scale
        return np.linalg.solve(w.T@w+np.eye(len(scale))*len(a)*.0001,w.T@b)/scale
    trial=[]; bundles={}
    for k in range(1,5):
        for pick in itertools.combinations(range(len(feat)),k):
            if len(set(pick)&{0,1,2})>1:continue
            a=X[:,pick]
            errs=[]
            for n in groups:
                train=g!=n
                resid=a[~train]@fit(a[train],y[train])-y[~train]
                errs.append(float(np.mean(resid**2)**.5))
            names=[feat[i] for i in pick]
            loss=np.mean(errs)+0.25*k
            rule=encode(dict(zip(names,fit(a,y))))
            trial.append(dict(keys='+'.join(names),cv90=errs[0],cv150=errs[1],criterion=loss))
            if k<=3 and set(pick)<={3,4,5,6,13}:bundles.setdefault('oxygen',[]).append((loss,rule))
            if 0 in pick:bundles.setdefault('hybrid',[]).append((loss,rule))
            if not set(pick)&{0,1,2}:bundles.setdefault('local',[]).append((loss,rule))
    rules={k:encode({k:1.}) for k in ('tip','ice','v05')}
    for k,choices in bundles.items():rules[k]=min(choices,key=lambda z:z[0])[1]
    table('search.csv',trial)
    save('laws.json',rules,True);print(len(trial),rules)
if __name__=='__main__':train()
