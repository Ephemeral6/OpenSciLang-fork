"""WCS inputs and independent-ID naming contrasts. No networking."""
from dataclasses import dataclass
from pathlib import Path
import csv
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"color-region-holdout"))
from dataset import geography,coordinates,features,responses,PAIRS,NAMES,sectors
sys.path.insert(0,str(HERE.parent/"color-unseen-pairs"))
from moments import indices,incident,averaged,balanced,risk,checks

AREAS=("AF","AP","NC","SA")
LEFT,RIGHT=map(np.array,zip(*[(i,j) for i,j,d in PAIRS]))
VERT=np.arange(len(PAIRS))>=320
assert np.array_equal(VERT,[d=="V" for i,j,d in PAIRS])


def save(folder,key,rows):
    assert rows
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/(key+".csv")).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@dataclass
class Sample:
    code:int
    name:str
    area:str
    n:int
    group:str
    close:int
    B:np.ndarray
    F:np.ndarray
    J:np.ndarray
    cross:np.ndarray


def sample(code,name,area,group,table):
    # One complete, strictly screened chart per speaker.
    d=np.array([table[t] for t in NAMES])
    _,flat=np.unique(d.ravel(),return_inverse=True)
    d=flat.reshape(d.shape)
    size=d.shape[1]
    r,s=indices(size)
    same=d[:,r]==d[:,s]
    close=int(np.sum(same.sum(axis=0)>304))
    c=same.mean(axis=1)
    left=d[LEFT]
    right=d[RIGHT]
    u=(left[:,r]==right[:,s])
    v=(left[:,s]==right[:,r])
    B=.5*(same[LEFT].astype(float)+same[RIGHT]-u-v)
    F=np.column_stack(((c[LEFT]+c[RIGHT])/2,abs(c[LEFT]-c[RIGHT])))
    C=(u.mean(axis=1)+v.mean(axis=1))/2
    J=B.mean(axis=1)
    np.testing.assert_allclose(F[:,0]-C,J,rtol=0,atol=3.e-15)
    return Sample(code,name,area,size,group,close,B,F,J,C)


def prepare(archive,lab,locations):
    places=geography(locations)
    V=features(coordinates(archive,lab))
    people=[sample(code,name,*places[code],table) for code,name,table in responses(archive)]
    assert len(people)==79 and sum(p.n for p in people)==1597
    assert [sum(p.area==g for p in people) for g in AREAS]==[14,25,16,24]
    return people,V


def screen(people):
    labels={p.group for p in people
            if len({z.area for z in people if z.group==p.group})>1}
    assert labels=={"[creole]","Chibchan"}
    out=[p for p in people if p.group not in labels and p.close==0]
    assert len(out)==68 and sum(p.n for p in out)==1374
    return out


def sources(people,target,subset=AREAS,equal=False):
    foreign=[z for z in subset if z!=target]
    assert foreign
    chunks=[[p for p in people if p.area==z] for z in foreign]
    assert all(chunks)
    def means(attr):
        return np.array([np.mean([getattr(p,attr) for p in chunk],axis=0) for chunk in chunks])
    w=np.array([len(a) for a in chunks]) if equal else np.ones(len(chunks))
    w=w/w.sum()
    F=np.column_stack(means("F"))
    J=w@means("J")
    C=w@means("cross")
    np.testing.assert_allclose(F[:,::2]@w-C,J,rtol=0,atol=3.e-15)
    return F,J,C


def rotate(x,shift):
    return np.roll(x.reshape((15,40)+x.shape[1:]),shift,axis=1).reshape(x.shape)


def designs(V,src,shift=0,move_f=False):
    F,J,C=src
    z=np.column_stack([V,rotate(F,shift) if move_f else F])
    return dict(intercept=V[:,:0],visual=V,base=z,
                plus=np.column_stack((z,rotate(J,shift))),
                cross=np.column_stack((z,rotate(C,shift))))
