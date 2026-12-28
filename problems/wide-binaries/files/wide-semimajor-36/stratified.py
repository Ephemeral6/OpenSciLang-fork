"""Post hoc refinement. Locate sampling-sensitive input rows, stratify a single
normal variable for each, and recompute both grids without dropping systems.
"""
from pathlib import Path
from dataclasses import replace
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter
import sys
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtr
from collect import read,curve
from explicit import draws,kernel,load,write,NAMES,probability,ll,summaries
from thermal import nodes,scrambled
from orbit_data import LN,MASS

CUT=np.r_[0.,ndtr(np.arange(-6.,1.)),1.]
AXIS={3:2,6:0}


def diagnose(val,x,groups):
    # Recompute each group median omitting one batch for one pair only.
    output=[]
    for key,method in (("v5","free"),("st","free"),("v5","jitter250"),
                       ("st","jitter250"),("st_34","jitter250")):
        a=val[:,:,NAMES.index(method)]
        full=ll(a.mean(axis=0))
        ids=np.array(groups[key])-1
        total=full[ids].sum(axis=0)
        calc=[]
        for i in ids:
            f=total-full[i]+ll(np.maximum(0.,a[:,i].sum(axis=0)-a[:,i]))
            med=summaries(probability(f,x),x)[:,0]
            calc.append([key,method,int(i+1),np.sqrt(len(a)-1)*np.std(med)])
        output.extend(calc)
        print("largest batch sensitivity",max(calc,key=lambda row:row[-1]))
    return output


def split(v,batch,grid,power):
    r,ratio,h,s=v
    index=AXIS[r.i]
    if r.i==6:
        # Flip sky x in both position and velocity. The lower tail of the
        # reflected normal corresponds to a smaller absolute v_x here.
        r=replace(r,y=r.y*[-1,1,1],sky=r.sky*[-1,1])
    assert r.y[index]>0
    x,pad=nodes(grid)
    inv=np.exp(-LN*x)
    result=np.zeros((len(NAMES),len(x)))
    for j,(lo,hi) in enumerate(zip(CUT[:-1],CUT[1:])):
        u=scrambled([240315,grid,r.i,batch,j],power,dim=5)
        u[:,index]=lo+u[:,index]*(hi-lo)
        assert np.min(u)>0 and np.max(u)<1
        data=draws(r,ratio,h,u)
        result+=(hi-lo)*kernel(data,inv,ratio,r.s/5000.,s/r.s)
    f=gaussian_filter1d(result,.5*MASS*grid,axis=-1,mode="constant",truncate=8.)
    return f[:,pad:-pad]


def main(root,base,fine,dest):
    dest.mkdir(parents=True,exist_ok=True)
    views,groups=load(root)
    output=[]
    trace=[]
    diagnostics=[]
    t=perf_counter()
    for src,tag,power in [(base,"base",14),(fine,"fine",15)]:
        x,a=read(src)
        grid=(len(x)-1)//2
        if tag=="fine":
            diagnostics.extend([["initial",*row] for row in diagnose(a,x,groups)])
        initial=a.mean(axis=0)
        # One job first for compilation. Then two threads.
        tasks=[(views[i-1],k,grid,power) for i in AXIS for k in range(len(a))]
        result=[split(*tasks[0])]
        with ThreadPoolExecutor(max_workers=2) as pool:
            for j,v in enumerate(pool.map(lambda t:split(*t),tasks[1:]),2):
                result.append(v)
                if j%4==0:
                    print(tag,j,len(tasks),round(perf_counter()-t,1),flush=True)
        for (view,k,_,_),calc in zip(tasks,result):
            a[k,view[0].i-1]=calc
        if tag=="fine":
            diagnostics.extend([["stratified",*row] for row in diagnose(a,x,groups)])
        for name,ids in groups.items():
            _,orig=curve(initial,x,ids)
            _,refined=curve(a.mean(axis=0),x,ids)
            _,leave=curve(np.maximum(0.,a.sum(axis=0)-a),x,ids)
            for j,m in enumerate(NAMES):
                output.append([tag,name,m,orig[j,0],refined[j,0],refined[j,0]-orig[j,0],
                               np.sqrt(len(a)-1)*np.std(leave[:,j,0])])
        folder=dest/tag
        folder.mkdir(exist_ok=True)
        np.savez(folder/"curve.npz",configuration=[len(a),grid,power,-1],values=a)
    write(dest/"refinement.csv","grid group method original updated change se",output)
    write(dest/"sensitivity.csv","stage group method pair se",diagnostics)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
