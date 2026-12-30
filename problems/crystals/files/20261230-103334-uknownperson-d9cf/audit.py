from runs import *
from evaluate import records,save,csvout
def one(task):
    s,t,seed,repo=task
    obj=Crystal(s)
    rr=[]
    for j,r in enumerate(t):
        assert r['i']==j
        x=obj.initial(seed,j)
        for k,v in obj.coords(x).items():assert np.max(abs(np.array(r['start'][k])-v))<1e-12
        end=r['end']
        Fm=np.linalg.solve(obj.c,np.array(end['cell']))
        du=np.array(end['atoms'])-obj.p@np.linalg.inv(obj.c)
        du=(du-np.rint(du))@obj.c;e=Fm-np.eye(3)
        x=np.r_[obj.scale*e[[0,1,2,0,0,1],[0,1,2,1,2,2]],(obj.rel.T@du).ravel()]
        val,grad=obj.evaluate(x)
        row=dict(hagg=s,start=j,E=r['E'],coordinate_delta=val-r['E'],gradient=max(abs(grad)),repo_delta='')
        if repo:
            E,_=crystal.best(end['cell'],end['atoms'])
            row['repo_delta']=E-r['E']
        rr.append(row)
    return rr
if __name__=='__main__':
    seed=read('seed.json')['seed']
    selected=read('selected.json')
    tasks=((s,t,seed,i in selected) for i,s,t in records())
    allr=[]
    with ProcessPoolExecutor(max_workers=5) as p:
        for r in p.map(one,tasks,chunksize=8):
            allr.extend(r)
            if len(allr)%3000==0:print(len(allr),flush=True)
    csvout('audit.csv',allr)
    repo=[abs(r['repo_delta']) for r in allr if r['repo_delta']!='']
    a=dict(n=len(allr),repo_n=len(repo),repo_gap=max(repo),maxgrad=max(r['gradient'] for r in allr),
          coordinate_gap=max(abs(r['coordinate_delta']) for r in allr))
    assert a['n']==17820 and len(repo)==len(selected)*3 and a['maxgrad']<1e-8 and max(a['repo_gap'],a['coordinate_gap'])<2e-11
    print(a)
    save('audit_summary.json',a)
