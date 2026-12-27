"""Post hoc leave-one-language removal and centered chart contrasts."""
from pathlib import Path
import sys
import numpy as np

from mix import weights,quantile90,load,save,PLACES


def project(data,table,keep):
    values=[]
    for target in PLACES:
        ids=np.flatnonzero(keep & (data.areas==target))
        donors=np.flatnonzero(keep & (data.areas!=target))
        u,v,mass,scale,_,_=weights(data.areas[donors])
        predicted=(table[donors[u]]+table[donors[v]])/2
        for j in ids:
            err=abs(predicted-table[j]).mean(axis=1)
            values.append([[row @ err/scale,quantile90(err,row,scale),err[row>0].max()] for row in mass])
    return np.array(values)


def leave_out(data):
    # Per area, form every pair just once and retain its loss. Regroup the
    # eligible pairs after every omission and recompute all probabilities.
    gains=np.zeros((len(data.people),3))
    for target in PLACES:
        y=data.d10
        ids=np.flatnonzero(data.areas==target)
        donors=np.flatnonzero(data.areas!=target)
        u,v=np.triu_indices(len(donors),1)
        predicted=(y[donors[u]]+y[donors[v]])/2
        err=np.array([abs(predicted-y[j]).mean(axis=1) for j in ids])
        for omitted in range(len(data.people)):
            retain=(donors[u]!=omitted)&(donors[v]!=omitted)
            remaining=donors[donors!=omitted]
            a,b,mass,scale,_,_=weights(data.areas[remaining])
            assert np.array_equal(remaining[a],donors[u[retain]])
            assert np.array_equal(remaining[b],donors[v[retain]])
            loss=err[ids!=omitted][:,retain]
            for sign,row in zip((1,-1),mass):
                gains[omitted]+=sign*np.array([
                    loss.sum(axis=0) @ row/scale,
                    sum(quantile90(line,row,scale) for line in loss),
                    loss[:,row>0].max(axis=1).sum()])
    return gains/(len(data.people)-1)


def run(archive,lab,geo,out):
    d=load(archive,lab,geo)
    vals=leave_out(d)
    for j in range(3):
        print(j,vals[:,j].min(),vals[:,j].max(),sum(vals[:,j]>0))
    print("positive max after removing",[d.people[i][1] for i,x in enumerate(vals[:,2]) if x>0])
    save(out,"omissions","omitted name area mae_gain q90_gain max_gain",
         ([*p[:3],*r] for p,r in zip(d.people,vals)))
    keep=np.ones(len(d.people),dtype=bool)
    rows=[]
    for tag,table,selected in [("mean_removed",d.d10-d.d10.mean(axis=1,keepdims=True),keep),
                               ("level_only",d.d10.mean(axis=1,keepdims=True),keep),
                               ("H",d.d10[:,:320],keep),("V",d.d10[:,320:],keep),
                               ("no_close",d.d10,d.dissimilar),("no_shared_label",d.d10,d.distinct)]:
        a=project(d,table,selected)
        gain=a[:,0]-a[:,1]
        rows.append([tag,len(a),*gain.mean(axis=0),*(gain>1e-12).sum(axis=0)])
        print(tag,len(a),gain.mean(axis=0),rows[-1][-3:])
    save(out,"diagnostics","variant languages mae_gain q90_gain max_gain lower_mae lower_q90 lower_max",rows)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
