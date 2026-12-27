"""WCS 20110316, reference coordinates and 20120228 location table. Offline only."""
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np
from skimage.color import deltaE_ciede2000

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/"color-foreground-transfer"))
from board import responses, source
from fit import tv_pair

PLACES = {
    "AF":{"Ivory Coast","Chad","Ghana","Sudan","Cameroon","Nigeria, Cameroon"},
    "AP":{"India","Indonesia","Indonesia (Irian Jaya)","Philippines",
          "Papua New Guinea","Australia"},
    "NC":{"USA","Mexico","Honduras","Canada","USA, Mexico","Panama","Guatemala"},
    "SA":{"Peru","Brazil","Surinam","Colombia","Columbia","Ecuador","Bolivia","Peru, Brazil"}
}
NAMES = [letter+str(col) for letter in "BCDEFGHI" for col in range(1,41)]
PAIRS = [(j,j-j%40+(j+1)%40,"H") for j in range(320)]+[(j,j+40,"V") for j in range(280)]
assert len({frozenset((j,k)) for j,k,d in PAIRS})==600


def geography(path):
    h="152a56d5a17f7624a2025c40c1fb6e609684c87f30b4d3ddd6144fe8c20cfbcc"
    if sha256(path.read_bytes()).hexdigest()!=h:
        raise ValueError("Use the original WCS_SIL_codes.html (20120228)")
    countries={place:g for g,places in PLACES.items() for place in places}
    result={}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "<td>" in line:
            i,_,_,family,country=re.findall(r"<td>(.*?)</td>",line)
            assert int(i) not in result
            result[int(i)]=(countries[country.rstrip("|")],family)
    assert set(result)==set(range(1,111))
    return result


def coordinates(archive,path):
    assert path.name=="cnum-vhcm-lab-new.txt"
    with ZipFile(archive) as z:
        table=z.read("WCS-Data-20110316/chip.txt").decode().splitlines()
    labels={line.split("\t")[0]:line.split("\t")[3] for line in table}
    lab={}
    for i,r,c,_,_,_,light,a,b in source(path.parent,path.name):
        assert labels[i]==r+c and r+c not in lab
        lab[r+c]=(float(light),float(a),float(b))
    assert len(lab)==330
    return np.array([lab[t] for t in NAMES])


def features(lab):
    u=lab[[i for i,j,d in PAIRS]]
    v=lab[[j for i,j,d in PAIRS]]
    de=deltaE_ciede2000(u,v)
    a,b=(np.linalg.norm(z[:,1:],axis=1) for z in (u,v))
    vertical=np.array([d=="V" for i,j,d in PAIRS],dtype=float)
    center=(u+v)/2
    x=np.column_stack((de,de**2,center[:,0],abs(u[:,0]-v[:,0]),(a+b)/2,
                       abs(a-b),center[:,1:],vertical))
    assert x.shape==(600,9) and np.isfinite(x).all()
    return x


def sectors(start=0,regions=10):
    length=40//regions
    assert length*regions==40
    assignment=np.array([((i%40-start)%40)//length for i,j,d in PAIRS])
    for k in range(regions):
        test=np.flatnonzero(assignment==k)
        vertices={v for z in test for v in PAIRS[z][:2]}
        train=np.array([h for h,(i,j,d) in enumerate(PAIRS) if i not in vertices and j not in vertices])
        assert len(test)==15*length and len(vertices)==8*(length+1)
        assert not vertices & {v for z in train for v in PAIRS[z][:2]}
        yield train,test


@dataclass
class Data:
    people: list
    x: np.ndarray
    d10: np.ndarray
    raw: np.ndarray
    switches: np.ndarray
    shared: set

    @property
    def areas(self):
        return np.array([p[2] for p in self.people])

    @property
    def distinct(self):
        return np.array([p[4] not in self.shared for p in self.people])

    @property
    def dissimilar(self):
        return np.array([p[5]==0 for p in self.people])


def load(archive,lab,locations):
    region=geography(locations)
    x=features(coordinates(archive,lab))
    people,measurements=[],[]
    family_areas=defaultdict(set)
    for i,name,values in responses(archive):
        group,family=region[i]
        family_areas[family].add(group)
        count=len(values["B1"])
        charts=list(zip(*(values[t] for t in NAMES)))
        close=sum(sum(q==s for q,s in zip(a,b))>304 for a,b in combinations(charts,2))
        people.append((i,name,group,count,family,close))
        measured=[]
        for a,b,_ in PAIRS:
            left,right=values[NAMES[a]],values[NAMES[b]]
            raw,balanced=tv_pair(left,right)
            changes=sum(u!=v for u,v in zip(left,right))/count
            assert 0 <= raw <= balanced+1e-12 and balanced <= changes+1e-12 <= 1+1e-12
            measured.append((balanced,raw,changes))
        measurements.append(measured)
    assert len(people)==79 and sum(p[3] for p in people)==1597
    shared={f for f,g in family_areas.items() if len(g)>1}
    return Data(people,x,*np.array(measurements).transpose(2,0,1),shared)
