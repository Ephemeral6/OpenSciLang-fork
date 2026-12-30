"""Local, full-reference validation set. Retain every outcome, including failures."""
from reference import *
import re
def one(item):
    id=item['id']
    t=time.perf_counter()
    x=coord(id)
    system=mbpol.System(x.tolist())
    v=mbpol.flat(x.tolist());initial=system.gradient(v)[0]
    trace=[]
    def gr(v):
        e,g=system.gradient(v)
        trace.append([e,max(map(abs,g))])
        if len(trace)%100==0:
            Path('relaxed',id+'.progress').write_text(str((len(trace),e,max(map(abs,g)),time.perf_counter()-t)))
        return e,g
    z,y,force=water.descend(v,gr,lambda a,b:[i+j for i,j in zip(a,b)],.05)
    system.close()
    path='relaxed/'+id+'.xyz'
    write_xyz(path,np.asarray(z).reshape(-1,3,3),'mb-pol')
    line,_=job(path,'mb-pol')
    checked=float(re.search(r' E = ([-.0-9]+)',line)[1])
    ok=bool(force<.05 and abs(checked-y)<.0002)
    out=dict(id=id,group=item['group'],initial=initial,energy=y,force=force,ok=ok,
             seconds=time.perf_counter()-t,evaluations=len(trace),log=line,xyz_sha256=sha(path))
    save('relaxed/'+id+'.json',dict(row=out,trace=trace))
    print(id,len(trace),force,out['seconds'],flush=True)
    return out
if __name__=='__main__':
    assert sha('predictions.csv')==read('prediction_lock.json')['predictions']
    use=[r for r in rows('catalog.csv') if r['group'] in ['transfer140','transfer155','transfer160']]
    assert len(use)==22
    Path('relaxed').mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        results=list(pool.map(one,use))
    table('relaxed_labels.csv',results)
