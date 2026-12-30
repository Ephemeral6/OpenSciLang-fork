"""Invoke reviewed OpenSciLang ice tools on local files."""
from common import *
import mbpol,time,contextlib,io,shutil
from concurrent.futures import ProcessPoolExecutor
if os.name=='nt' and shutil.which('g++'):
    dll_search=os.add_dll_directory(str(Path(shutil.which('g++')).resolve().parent))
os.environ.setdefault('MBX_LIB',str(Path('../hl-mbx/mbx.dll').resolve()))
def job(path,model):
    lib=mbpol if model=='mb-pol' else water
    old=sys.argv[:]
    output=io.StringIO()
    output.reconfigure=lambda **kw:None
    sys.argv=[lib.__name__+'.py','check',path]+([] if model=='mb-pol' else ['--model',model])
    start=time.perf_counter()
    try:
        with contextlib.redirect_stdout(output):
            try:lib.main()
            except SystemExit as e:
                if e.code not in (None,0):raise ValueError(output.getvalue())
    finally:sys.argv=old
    return output.getvalue().strip(),time.perf_counter()-start
def compute(id):
    import re
    path='xyz/'+id+'.xyz'
    renamed='mb_inputs/'+id+'.xyz'
    raw=Path(path).read_text(encoding='ascii')
    Path(renamed).write_text(raw.replace(raw.splitlines()[1],'model=mb-pol',1),encoding='ascii')
    line,cost=job(renamed,'mb-pol')
    y=float(re.search(r' E = ([-.0-9]+)',line)[1]);f=float(line.split('largest force ')[-1])
    assert np.isfinite(y) and np.isfinite(f)
    return dict(id=id,energy=y,force=f,seconds=cost,log=line)
def cheap(id):
    path='xyz/'+id+'.xyz'
    logs={}
    import re
    for t,model in enumerate(water.MODELS):
        line,cost=job(path,model)
        logs[model]=float(re.search(r' E = ([-.0-9]+)',line)[1])
        logs[model+'_log']=line
    return dict(id=id,**logs)
def control():
    import re
    Path('controls').mkdir(exist_ok=True)
    src=Path('../../problems/ice/files/ice-baseline')
    ans=[]
    for p in sorted(src.glob('mb-pol-*.xyz')):
        if not any(str(n) in p.name for n in [90,150,175]):continue
        f='controls/'+p.name;shutil.copyfile(p,f)
        line,dt=job(f,'mb-pol')
        e=float(re.search(r' E = ([-.0-9]+)',line)[1])
        expected=float(re.search(r'E=([-.0-9]+)',p.read_text().splitlines()[1])[1])
        ans.append(dict(file=f,seconds=dt,energy=e,expected=expected,difference=e-expected,log=line))
        print(line,round(dt,4),e-expected,flush=True)
    assert len(ans)==6 and max(abs(r['difference']) for r in ans)<=.0002
    table('controls.csv',ans)
def run(batch):
    cat=rows('catalog.csv')
    Path('mb_inputs').mkdir(exist_ok=True)
    if batch=='train':use=[r['id'] for r in cat if r['split']=='train']
    elif batch=='check':use=sorted(set(r['id'] for r in cat))
    elif batch=='test':
        assert sha('predictions.csv')==read('prediction_lock.json')['predictions']
        use=[r['id'] for r in cat if r['split'] in ['test','matched']]
    else:raise ValueError(batch)
    t=time.perf_counter()
    with ProcessPoolExecutor(max_workers=5) as pool:
        out=[]
        for i,r in enumerate(pool.map(cheap if batch=='check' else compute,use)):
            out.append(r)
            if i%25==0:print(batch,i,round(time.perf_counter()-t,3),flush=True)
    table(batch+'_labels.csv',out)
    print(batch,len(out),time.perf_counter()-t)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='calibrate':control()
    else:run(mode)
