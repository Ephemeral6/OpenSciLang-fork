"""Produce aggregate statistics at language, geographical and chart levels."""
import csv
from pathlib import Path
import sys

import numpy as np

from dataset import load, NAMES, PAIRS, PLACES, sectors
from models import compare, controls, gain, rich


def save(out,name,columns,rows):
    with (out/(name+".csv")).open("x",encoding="utf-8",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow(columns.split())
        for row in rows:
            w.writerow([f"{v:.12f}" if isinstance(v,(float,np.floating)) else v for v in row])


def line(loss):
    a=loss.reshape(-1,4).mean(axis=0)
    return [*a,a[2]-a[3]]


HEADER="constant donor visual augmented gain"


def primary(data,out):
    y=data.d10
    loss,routes=compare(data.x,y,data.areas)
    change=gain(loss).mean(axis=1)
    save(out,"languages","language name area speakers shared_family close_pairs "+HEADER+" H_gain V_gain",
         ([i,name,region,m,int(family in data.shared),close,*line(loss[j]),gain(loss[j,:320]).mean(),
           gain(loss[j,320:]).mean()] for j,(i,name,region,m,family,close) in enumerate(data.people)))
    route_rows=[]
    for r in routes:
        errors=r.losses(y)
        route_rows.append([r.target,r.source,len(r.evaluate),len(r.donor),len(r.fit),
                           *line(errors),np.sum(gain(errors).mean(axis=1)>0)])
    save(out,"routes","target source n_test n_donor n_fit "+HEADER+" better",route_rows)
    group_rows=[]
    for area in PLACES:
        member=data.areas==area
        group_rows.append([area,member.sum(),sum(p[3] for p in data.people if p[2]==area),
                           *line(loss[member]),np.sum(change[member]>0)])
    save(out,"regions","area languages people "+HEADER+" better",group_rows)
    rows=[]
    for k,(i,j,d) in enumerate(PAIRS):
        rows.append([NAMES[i],NAMES[j],d,i%40+1,data.x[k,0],y[:,k].mean(),*line(loss[:,k])])
    save(out,"edges","first second direction column de2000 D10 "+HEADER,rows)
    bins=[]
    for j,(train,test) in enumerate(sectors()):
        bins.append([j+1,len(train),len(test),*line(loss[:,test])])
    save(out,"sectors","sector train test "+HEADER,bins)
    print("main",line(loss),"languages",np.sum(change>0),"routes",
          sum(r[-2]>0 for r in route_rows),"sectors",sum(r[-1]>0 for r in bins))
    for r in group_rows:
        print(r)
    return loss


def rotations(data,out,base):
    rows=[]
    for k in range(40):
        loss,routes=compare(data.x,data.d10,data.areas,rotation=k)
        assert np.allclose(loss[:,:,2],base[:,:,2],rtol=0,atol=1e-12)
        if k==0:
            assert np.allclose(loss,base,atol=1e-12,rtol=0)
        diff=gain(loss)
        rows.append([k,*line(loss),np.sum(diff.mean(axis=1)>0),
                     *(diff[data.areas==g].mean() for g in PLACES),diff[:,:320].mean(),
                     diff[:,320:].mean(),*[gain(r.losses(data.d10)).mean() for r in routes]])
    names=" ".join(g for g in PLACES)
    by_route=" ".join(r.target+"_from_"+r.source for r in routes)
    save(out,"rotations","shift "+HEADER+" better "+names+" H V "+by_route,rows)
    print("shift tail",sum(r[5]>=rows[0][5]-1e-12 for r in rows),
          "best shifted",max((r[5],r[0]) for r in rows[1:]))


def variants(data,out,loss):
    rows=[]
    def record(tag,r,a,people):
        vec=gain(r).mean(axis=1)
        rows.append([tag,len(vec),people,r.shape[1],*line(r),np.sum(vec>0),
                     *(vec[a==g].mean() if np.any(a==g) else "" for g in PLACES)])
        print(tag,*(round(x,7) for x in rows[-1][6:9]),rows[-1][9])

    def extra(tag,x=None,y=None,mask=None,**kwargs):
        x=data.x if x is None else x
        y=data.d10 if y is None else y
        mask=np.ones(len(y),dtype=bool) if mask is None else mask
        a=data.areas[mask]
        r,_=compare(x,y[mask],a,**kwargs)
        people=sum(p[3] for p,k in zip(data.people,mask) if k)
        record(tag,r,a,people)

    n=sum(p[3] for p in data.people)
    record("main",loss,data.areas,n)
    record("H",loss[:,:320],data.areas,n)
    record("V",loss[:,320:],data.areas,n)
    extra("raw_D",y=data.raw)
    extra("switch_R",y=data.switches)
    extra("R_from_D10",y=data.switches,signal=data.d10)
    extra("D10_from_R",signal=data.switches)
    extra("rich",x=rich(data.x))
    extra("distance",x=data.x[:,:2])
    extra("no_cross_area_labels",mask=data.distinct)
    extra("no_close",mask=data.dissimilar)
    extra("both_filters",mask=data.distinct & data.dissimilar)
    for k in [1,2,3]:
        extra("origin_"+str(k),splits=list(sectors(k)))
    for k in [5,20]:
        extra("sectors_"+str(k),splits=list(sectors(regions=k)))
    for g in PLACES:
        extra("drop_"+g,mask=data.areas!=g)
    save(out,"variants","setting languages people edges "+HEADER+" better "+" ".join(PLACES),rows)


def jackknife(data,out):
    y=data.d10
    rows=[]
    for i,(num,name,region,*_) in enumerate(data.people):
        keep=np.arange(len(y))!=i
        loss,_=compare(data.x,y[keep],data.areas[keep])
        rows.append([num,name,region,*line(loss)])
    v=np.array([row[-1] for row in rows])
    save(out,"deletions","omitted name area "+HEADER,rows)
    print("leave one language",v.min(),v.max(),"jackknife se",np.sqrt(len(v)-1)*v.std())


def main(archive,lab,locations,out):
    controls()
    out.mkdir(parents=True,exist_ok=False)
    data=load(archive,lab,locations)
    loss=primary(data,out)
    rotations(data,out,loss)
    variants(data,out,loss)
    jackknife(data,out)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
