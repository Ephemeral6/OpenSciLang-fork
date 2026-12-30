import sys,csv
from pathlib import Path
from collections import Counter
from time import process_time,perf_counter
from energy import rigid,evaluate,relax
import numpy as np

ROOT='20261226-115759-gavinnull-f546'


def inputs(root):
    a=root/'ice-baseline'
    b=root/ROOT
    return {
        "n12":a/'n12.xyz',"n20":a/'n20.xyz',
        "90i":a/'tip4p-n90-ice.xyz',"90d":a/'tip4p-n90.xyz',
        "140i":b/'r2/n140-ice-B-s2.xyz',"140d":b/'r2/n140-noice-D-s2.xyz',
        "160i":b/'tip4p-n160-ice.xyz',"160d":b/'tip4p-n160-noice.xyz'}


def load(path):
    lines=path.read_text(encoding='utf8').splitlines()
    n=int(lines[0])
    assert len(lines)==n+2 and 'model=tip4p ' in lines[1] and n%3==0
    assert [s.split()[0] for s in lines[2:]]==list('OHH')*(n//3)
    return np.array([row.split()[1:] for row in lines[2:]],float).reshape(-1,3,3)


def norm(v):
    return np.linalg.norm(v,axis=-1)


def unit(v):
    return v/norm(v)[...,None]


def edges(x):
    oxy=x[:,0]
    graph={}
    near=norm(oxy[:,None,:]-oxy[None,:,:])<3.5
    for h in (1,2):
        first=unit(oxy-x[:,h])
        last=unit(oxy[None,:,:]-x[:,None,h,:])
        cos=np.einsum('ik,ijk->ij',first,last)
        for i,j in zip(*np.where(near & (cos < -np.sqrt(.75)))):
            graph.setdefault((int(i),int(j)),[]).append(h)
    return graph


def cycles(graph,stop=6):
    def extend(path):
        for j in sorted(adj[path[-1]]):
            if j==path[0] and len(path)>=3:
                yield path
            if j>path[0] and j not in path and len(path)<stop:
                yield from extend(path+(j,))
    adj={i:[] for i,j in graph}
    for i,j in graph:
        adj.setdefault(j,[])
        adj[i].append(j)
    for i in sorted(adj):
        yield from extend((i,))


def propose(x,g,ring):
    out=x.copy()
    goal=set(g)
    for j,i in enumerate(ring):
        old=ring[(j+1)%len(ring)]
        new=ring[j-1]
        h,=g[i,old]
        out[i,h]=out[new,0]
        goal.remove((i,old))
        goal.add((i,new))
    out[:,1:]=out[:,0,None,:]+rigid(out)[:,:2]
    return out,goal


def xyz(f,key,x):
    f.write(str(3*len(x))+"\nmodel=tip4p "+key+"\n")
    for row in x:
        for atom,point in zip("OHH",row):
            f.write(f"{atom} {point[0]:.8f} {point[1]:.8f} {point[2]:.8f}\n")


def write_csv(path,rows):
    with path.open("w",encoding="utf8",newline="") as f:
        z=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        z.writeheader()
        z.writerows(rows)


def run(root,out,quick=False):
    out.mkdir(exist_ok=True,parents=True)
    rows=[]
    cases=[]
    timing=[]
    wall,cpu=perf_counter(),process_time()
    with (out/'starts.xyz').open('w',encoding='ascii',newline='') as first, \
         (out/'end.xyz').open('w',encoding='ascii',newline='') as final:
        for tag,path in inputs(root).items():
            mols=load(path)
            g=edges(mols)
            assert all(len(v)==1 for v in g.values())
            assert not any((j,i) in g for i,j in g)
            assert len(set((i,x[0]) for (i,j),x in g.items()))==len(g)
            rings=sorted(cycles(g),key=lambda p:(len(p),p))
            assert len(rings)==len(set(rings))
            E,T,M=evaluate(mols)
            xyz(first,tag,mols)
            cases.append(dict(tag=tag,n=len(mols),start=path.relative_to(root).as_posix(),
                              energy=E,max_torque=T,max_force=M,bonds=len(g),cycles=len(rings)))
            print(tag,len(mols),len(rings),E,T,M,flush=True)
            if quick:
                rings=[next(c for c in rings if len(c)==6)]
            for index,ring in enumerate(rings):
                trial,goal=propose(mols,g,ring)
                mask=sum(i in goal for i in edges(trial))
                for mode in (['fixed','direct','released'] if len(ring)==6 else ['fixed','direct']):
                    initial=constrained if mode=='released' else trial
                    x,r=relax(initial,mode=='fixed')
                    if mode=='fixed':
                        constrained=x
                    key=f"{tag}-{index:02d}-{mode}"
                    xyz(final,key,x)
                    now=set(edges(x))
                    rev=sum((ring[j],ring[j-1]) in now for j in range(len(ring)))
                    elapsed=r.pop('seconds')
                    timing.append(dict(trial=key,seconds=elapsed))
                    delta=r['energy']-E
                    rows.append(dict(trial=key,tag=tag,k=len(ring),index=index,
                                     vertices=" ".join(map(str,ring)),mode=mode,
                                     delta=delta,lower=int(delta<-.001),**r,
                                     target_present=mask,target_size=len(goal),reversed=rev,
                                     final_bonds=len(now),exact=int(now==goal),
                                     returned=int(now==set(g)),changed=len(now^set(g)),
                                     oxygen_max=max(norm(x[:,0]-mols[:,0]))))
            final.flush()
            write_csv(out/'trials.csv',rows)
            write_csv(out/'inputs.csv',cases)
            write_csv(out/'timing.csv',timing)
            print(tag,"complete",len(rows),"trials",sum(1-r['converged'] for r in rows),
                  "unconverged",round(perf_counter()-wall,2),"s",flush=True)
    print("total",len(rows),"wall",perf_counter()-wall,"CPU",process_time()-cpu)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]),Path(sys.argv[2]),"--quick" in sys.argv[3:])
