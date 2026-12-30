"""Each worker sees only the stacking word and the seed."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
from models import *
from ewald3 import Crystal,precondition,relax,np
from concurrent.futures import ProcessPoolExecutor
import gzip, time,platform
import crystal
def compute(arg):
    s,seed=arg
    o=Crystal(s);t=Crystal(s,alpha=1.43,cut=59)
    h=precondition(o)
    data=[]
    for idx in range(3):
        x=o.initial(seed,idx)
        opt,hist,calls=relax(o,x,H0=h)
        e,g=t.evaluate(opt)
        data.append(dict(i=idx,start=o.coords(x),end=o.coords(opt),history=hist,calls=calls,E=e,split=e-hist[-1][0],gradient=max(abs(g))))
    return dict(hagg=s,tries=data)
def main():
    seed=read('seed.json')['seed']
    ws=[x['hagg'] for x in read('predictions.json')['all']]
    assert len(set(ws))==len(ws)==5940
    meta={'start':now(),'numpy':np.__version__,'python':platform.python_version(),'hashes':{f:sha(f) for f in ['runs.py','ewald3.py','predictions.json']}}
    ctl=[]
    for s in ['-','-+','-------+-+-+','++++-+--++----+-']:
        obj=compute((s,seed))
        for r in obj['tries']:
            end=r['end'];r['repo'],_=crystal.best(end['cell'],end['atoms'])
            assert abs(r['repo']-r['E'])<2.e-11
        ctl.append(obj)
    Path('controls.json').write_text(json.dumps(ctl),encoding='ascii')
    workers=int(sys.argv[1]);meta['workers']=workers
    start=time.perf_counter();bad=[]
    with ProcessPoolExecutor(max_workers=workers) as pool, open('free.csv','w',newline='') as f,gzip.open('endpoints.jsonl.gz','wt',encoding='ascii',compresslevel=3) as gf:
        w=csv.writer(f);w.writerow(['hagg','N','E3','spread','split','grad','calls','ok'])
        for i,obj in enumerate(pool.map(compute,[(s,seed) for s in ws],chunksize=5)):
            s=obj['hagg'];d=obj['tries'];en=[r['E'] for r in d]
            gap=max(en)-min(en);split=max(abs(r['split']) for r in d);grad=max(r['gradient'] for r in d)
            ok=gap<2e-11 and split<2e-11 and grad<1e-8
            if not ok:bad.append(s)
            gf.write(json.dumps(obj,allow_nan=False,separators=(',',':'))+'\n')
            w.writerow([s,len(s),min(en),gap,split,grad,sum(r['calls'] for r in d),ok])
            if i%100==0 or not ok:
                print(i,s,round(time.perf_counter()-start,2),len(bad),flush=True)
                f.flush();gf.flush()
    meta.update(finish=now(),cases=i+1,bad=bad,seconds=time.perf_counter()-start)
    print(meta);Path('run_meta.json').write_text(json.dumps(meta,indent=2),encoding='ascii')
if __name__=='__main__':main()
