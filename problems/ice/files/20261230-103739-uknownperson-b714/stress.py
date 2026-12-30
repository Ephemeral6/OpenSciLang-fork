"""Locked equal-O control and evaluator checks. Does not fit any model."""
from features import *
from reference import job,mbpol
import time,re
def rotate_second(x):
    O=x[:,0];i=int(np.argmin(np.linalg.norm(O-O.mean(axis=0),axis=1)))
    a=x[i,1]-x[i,0];a=a/np.linalg.norm(a)
    h=x[i,2]-x[i,0]
    c,s=math.cos(math.pi/6),math.sin(math.pi/6)
    y=x.copy()
    y[i,2]=x[i,0]+c*h+s*np.cross(a,h)+(1-c)*a*(h@a)
    assert np.array_equal(x[:,0],y[:,0])
    return y,i
def direct(path):
    line,elapsed=job(path,'mb-pol')
    return float(re.search(r'E = ([-.0-9]+)',line)[1]),line,elapsed
def run():
    rules=read('laws.json')
    check={r['id']:r for r in rows('check_labels.csv')}
    pp=rows('predictions.csv')
    dev={k:max(abs(float(r[k])-float(check[r['id']][m])) for r in pp) for k,m in zip(['tip','v05','ice'],water.MODELS)}
    assert max(dev.values())<.0002
    Y={r['id']:float(r['energy']) for r in rows('test_labels.csv')}
    out=[];deltas=[];dual=[]
    Path('stress').mkdir(exist_ok=True)
    samples=[]
    for n in (140,155,160):
        id=min(r['id'] for r in pp if r['group']=='transfer'+str(n))
        x=coord(id);z,i=rotate_second(x)
        r=np.array([[0.,-1,0],[0,0,1],[-1,0,0]])
        assert np.linalg.det(r)>0
        for name,v in [('rotation',x@r),('translation',x+[1,-3,2]),('molecule_order',x[::-1]),('swap_h',x[:,[0,2,1]]),('O_fixed',z)]:
            path='stress/'+id+'_'+name+'.xyz'
            write_xyz(path,v,'mb-pol')
            samples.append((id,n,name,path,i))
            ref=desc(x); vv=desc(v)
            pred={k:sum(rule['terms'][f]*(vv[f]-ref[f]) for f in rule['terms']) for k,rule in rules.items()}
            if name=='O_fixed': assert pred['oxygen']==0
            else:assert max(map(abs,pred.values()))<1.e-6
            deltas.append(dict(id=id,n=n,probe=name,path=path,atom_index_0=i,**pred))
    table('stress_predictions.csv',deltas)
    for id,n,name,path,i in samples:
        E,line,dt=direct(path)
        delta=E-Y[id]
        if name!='O_fixed':assert abs(delta)<.0002
        out.append(dict(id=id,n=n,probe=name,xyz=path,base=Y[id],new=E,delta=delta,seconds=dt,log=line))
        print(id,n,name,delta,flush=True)
    table('stress_labels.csv',out)
    # Check the external wrapper by central finite difference in one coordinate per size.
    for id,n,name,path,i in samples:
        if name!='O_fixed':continue
        raw=coord(id);s=mbpol.System(raw.tolist());a=np.array(mbpol.flat(raw.tolist()))
        E,g=s.gradient(a)
        j=9*i+6;h=1.e-5
        b=np.zeros(len(a));b[j]=h
        fd=(s.gradient(a+b)[0]-s.gradient(a-b)[0])/(2*h)
        s.close()
        dual.append(dict(id=id,n=n,j=j,analytic=g[j],central=fd,diff=abs(fd-g[j])))
    assert max(q['diff'] for q in dual)<.001
    save('checks.json',dict(baseline_max=dev,finite_differences=dual,probe_error=max(abs(r['delta']) for r in out if r['probe']!='O_fixed')))
if __name__=='__main__':run()
