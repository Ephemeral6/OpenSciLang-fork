"""Constrained four-state comparison of disjoint directed ring reversals."""
from pathlib import Path
from time import perf_counter,process_time
import sys
import numpy as np
from scipy.optimize import minimize

files=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(files/'ice-second-rings'))
from second import TAGS,read,dump
from rings import edges,propose,write_csv
from energy import rigid,pose
from modes import frames

POLICIES=('frozen','rings','near','full')
STATES=('0','A','B','AB')


def pick(one,two,start):
    first={r['trial']:r for r in read(one/'trials.csv') if r['mode']=='direct'}
    good={r['trial'] for r in read(one/'verified.csv') if r['category_retained']=='1'}
    second={r['trial'] for r in read(two/'eligibility.csv') if r['accepted']=='1'}
    special={r['trial'] for r in read(two/'switches.csv')}
    groups={}
    ordered=0
    for r in sorted(read(two/'second.csv'),key=lambda t:t['trial']):
        a,b=r['via'],r['original']
        if not b or r['overlap']!='0' or r['trial'] not in second or r['target']!='1':
            continue
        if not all(k in good and first[k]['exact']=='1' for k in (a,b)):
            continue
        ordered+=1
        pair=tuple(sorted((a,b)))
        if pair in groups:
            assert abs(groups[pair]['ref']-float(r['interaction']))<1e-8
            continue
        u,v=[list(map(int,first[k]['vertices'].split())) for k in (a,b)]
        assert not set(u)&set(v) and v==list(map(int,r['vertices'].split()))
        tag=r['tag']
        x=start[tag][:,0]
        d=float(np.linalg.norm(x[u,None,:]-x[None,v,:],axis=-1).min())
        groups[pair]=dict(trial=r['trial'],tag=tag,via=a,other=b,nearest=d,
                          first=first[a]['vertices'],last=first[b]['vertices'],
                          ref=float(r['interaction']),single=float(first[b]['delta']),
                          later=float(r['second_delta']),target_energy=float(r['energy']))
    assert ordered==378 and len(groups)==369
    kept=[]
    for tag in TAGS:
        rows=[r for r in groups.values() if r['tag']==tag and r['trial'] not in special]
        rows.sort(key=lambda r:(r['nearest'],r['trial']))
        for i in range(6):
            j=i*(len(rows)-1)//5
            kept.append(dict(**rows[j],sample='main',index=j,count=len(rows)))
    for r in groups.values():
        if r['trial'] in special:
            kept.append(dict(**r,sample='switch',index='',count=''))
    assert len(kept)==len({r['trial'] for r in kept})==38
    return kept


def setup(x,r):
    g=edges(x)
    u,v=(list(map(int,r[k].split())) for k in ('first','last'))
    a,ga=propose(x,g,u)
    b,gb=propose(x,g,v)
    m=x.copy()
    m[:,1:]=x[:,0,None,:]+rigid(x)[:,:2]
    ab=m.copy()
    ab[u]=a[u]
    ab[v]=b[v]
    assert np.array_equal(a[v],m[v]) and np.array_equal(b[u],m[u])
    goals=[set(g),ga,gb,ga^gb^set(g)]
    rings=sorted(u+v)
    dist=np.linalg.norm(m[:,None,0,:]-m[None,rings,0,:],axis=-1)
    near=np.where(np.min(dist,axis=1)<3.5)[0].tolist()
    assert set(rings)<=set(near)
    return [m,a,b,ab],goals,[[],rings,near,list(range(len(m)))],u,v


def mixed(values):
    x,a,b,y=values
    return (y-a)-(b-x)


def charge_cross(u,v,states):
    # Reconstruct M from the centroid of the two H (not from rigid()).
    def sites(mols):
        o,h,k=mols.transpose(1,0,2)
        center=(h+k)/2-o
        m=o+.15*center/np.linalg.norm(center,axis=1)[:,None]
        return np.stack((h,k,m),axis=1).reshape(-1,3)
    old,a,b,_=states
    p,q=sites(old[u]),sites(old[v])
    z,w=sites(a[u]),sites(b[v])
    qq=np.outer(np.tile([.52,.52,-1.04],len(u)),np.tile([.52,.52,-1.04],len(v)))
    def cross(s,t):
        def inv(l,r):
            return 1/np.linalg.norm(l[:,None,:]-r[None,:,:],axis=2)
        return float(1389.3526*np.sum(qq*((inv(s,t)-inv(s,q))-(inv(p,t)-inv(p,q)))))
    assert cross(z,q)==0 and cross(p,w)==0
    return cross(z,w)


def restricted(mols,free):
    n=len(mols)
    x=mols.copy()
    idx=np.array(free,dtype=int)
    use=np.arange(6*n).reshape(2,n,3)[:,idx].ravel()
    calls=0
    codes=[]
    # Optimize in the selected subspace. Recheck physical gradients at zero rotation.
    for _ in range(3):
        o=x[:,0].copy()
        base=rigid(x)
        z=np.zeros(6*n)
        def fun(v):
            z[use]=v
            en,grad=pose(o,base,z,False)[:2]
            return en,grad[use]
        if free:
            res=minimize(fun,np.zeros(len(use)),jac=True,method='L-BFGS-B',
                         options=dict(maxiter=1400,maxcor=14,maxls=42,gtol=2e-6,ftol=1e-16))
            codes.append(res.status)
            calls+=res.nfev
            z[use]=res.x
            x=pose(o,base,z,False)[2]
        val,grad=pose(x[:,0],rigid(x),np.zeros(6*n),False)[:2]
        peak=float(np.max(np.abs(grad[use]),initial=0.))
        if peak<1.e-4:
            break
    pinned=np.setdiff1d(np.arange(n),idx)
    assert np.max(np.abs(x[pinned]-mols[pinned]),initial=0)<1.e-10
    assert np.isfinite(val) and np.all(np.isfinite(x))
    return x,dict(energy=val,free_grad=peak,whole_grad=float(np.max(np.abs(grad))),
                  calls=calls,status=' '.join(map(str,codes)),passed=int(peak<1.e-4))


def run(one,two,out):
    tic,cpu=perf_counter(),process_time()
    out.mkdir(parents=True,exist_ok=True)
    start={k:x for k,x in frames(one/'starts.xyz') if k in TAGS}
    kept=pick(one,two,start)
    write_csv(out/'selection.csv',kept)
    rows=[]
    with (out/'coupled.xyz').open('w',encoding='ascii',newline='') as f:
        seen=set()
        for r in kept:
            states,goals,masks,u,v=setup(start[r['tag']],r)
            cross=charge_cross(u,v,states)
            shift=np.array([4.1,-3.2,1.96])
            shifted=charge_cross(u,v,[m+shift for m in states])
            assert abs(shifted-cross)<1.e-9
            for policy,mask in zip(POLICIES,masks):
                energies=[]
                for state,mols,goal in zip(STATES,states,goals):
                    key=r['trial']+'-'+policy+'-'+state
                    if policy=='frozen' and state=='0':
                        key=r['tag']
                    x,stats=restricted(mols,mask)
                    if key not in seen:
                        dump(f,key,x,precision=9)
                        seen.add(key)
                    energies.append(stats['energy'])
                    rows.append(dict(trial=r['trial'],sample=r['sample'],policy=policy,
                                     state=state,frame=key,moving=len(mask),**stats,
                                     exact=int(set(edges(x))==goal),
                                     cross=cross if policy=='frozen' and state=='AB' else '',
                                     shift_error=abs(shifted-cross) if policy=='frozen' and state=='AB' else ''))
                if policy=='frozen':
                    assert abs(mixed(energies)-cross)<1.e-8
            f.flush()
            write_csv(out/'states.csv',rows)
            print(r['trial'],len(rows),len(seen),round(perf_counter()-tic,2),flush=True)
    print('total',len(rows),len(seen),'failures',sum(1-r['passed'] for r in rows),
          'wall',perf_counter()-tic,'CPU',process_time()-cpu)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(*map(Path,sys.argv[1:4]))
