"""Keep failed trials; repeat only the same initial states with a conservative inverse Hessian."""
from runs import *
def repair(data):
    s,idx,old,seed=data
    o=Crystal(s);t=Crystal(s,alpha=1.43,cut=59)
    x=o.initial(seed,idx)
    assert o.coords(x)==old['start']
    e=np.array(old['end']['atoms'])-o.p@np.linalg.inv(o.c);e-=np.rint(e)
    mag=np.linalg.norm(e@o.c,axis=1).max()
    H=np.eye(o.size)*o.n/180;H[:6,:6]*=.52
    z,tr,k=relax(o,x,H0=H)
    E,G=t.evaluate(z)
    return dict(hagg=s,old_shift=mag,i=idx,E=E,start=old['start'],end=o.coords(z),history=tr,calls=k,split=E-tr[-1][0],gradient=max(abs(G)))
def main():
    data=[]
    seed=read('seed.json')['seed']
    with gzip.open('endpoints.jsonl.gz','rt') as f:
        for i,line in enumerate(f):
            r=json.loads(line)
            for a in r['tries']:
                if a['gradient']>=1e-8 or abs(a['split'])>=2e-11:data.append((r['hagg'],a['i'],a,seed))
    assert i==5939
    print('failed starts',len(data),flush=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        fixed=list(pool.map(repair,data))
    with gzip.open('repairs.jsonl.gz','wt',encoding='ascii') as g:
        for r in fixed:g.write(json.dumps(r)+'\n')
    print('recoveries',len(fixed),'min/max initial final shift',min(r['old_shift'] for r in fixed),max(r['old_shift'] for r in fixed),'worst gradient',max(r['gradient'] for r in fixed))
if __name__=='__main__':main()
