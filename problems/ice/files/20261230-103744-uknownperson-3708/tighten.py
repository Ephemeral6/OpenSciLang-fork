"""Post-hoc sensitivity from each terminal geometry, separate files and unchanged primary protocol."""
from reference import *
import re
def tighten(rec):
    key=rec['id']
    src=Path('relaxed',key+'.xyz')
    assert sha(src)==rec['xyz_sha256']
    _,mols=next(water.read(src))
    t=time.perf_counter()
    sys=mbpol.System(mols)
    trace=[]
    def gradient(v):
        e,g=sys.gradient(v)
        trace.append([e,max(map(abs,g))])
        return e,g
    try:
        x,y,force=water.descend(mbpol.flat(mols),gradient,lambda a,b:[i+j for i,j in zip(a,b)],.005)
    finally:sys.close()
    f='tight/'+key+'.xyz'
    write_xyz(f,np.asarray(x).reshape(-1,3,3),'mb-pol')
    log,_=job(f,'mb-pol')
    checked=float(re.search(r' E = ([-.0-9]+)',log)[1])
    assert abs(trace[0][0]-float(rec['energy']))<.00001
    row=dict(id=key,group=rec['group'],energy=y,force=force,delta=y-float(rec['energy']),
        ok=bool(force<.005 and abs(checked-y)<.0002),seconds=time.perf_counter()-t,evaluations=len(trace),log=log,xyz_sha256=sha(f))
    save('tight/'+key+'.json',dict(row=row,trace=trace))
    print(key,len(trace),force,row['delta'],flush=True)
    return row
if __name__=='__main__':
    Path('tight').mkdir(exist_ok=True)
    batch=rows('relaxed_labels.csv')
    assert len(batch)==22 and all(r['ok']=='True' for r in batch)
    with ProcessPoolExecutor(max_workers=5) as pool:
        result=list(pool.map(tighten,batch))
    table('tight_labels.csv',result)
