"""Read the four public tables with integer identifiers and pinned LF content.
The published sample and two 75-row versions belong to their cited providers.
No download, external model execution or dependency on a private directory.
"""
from dataclasses import dataclass
import csv
import hashlib
from pathlib import Path
from math import cos, sin, sqrt, atan2, pi, radians, hypot, log
import numpy as np

DIGEST={
    "chae_2026_data.csv":"8a7159b96230de4cd9d3fa43ba1cbf0451d1f25a159f50ae54568cd013029192",
    "chae_2026_gaia.csv":"0ba1b9b42c89159c05e895d6c857ce7aacf6b2e4fb379241a6f3fc11ab467bd5",
    "gaia_purewb_3D_valueadded_basic75.csv":"f871a3f8e91b6b8d1b759b9e65f1a812586d876185b93883d3bd0eccaed9f477",
    "gaia_purewb_3D_valueadded_basic75_corrected.csv":"605f002a4d576d9856bbca549a09f97b58044919088394a85ff58e60e604299c",
}
PC=3.085677581e16
AU=1.496e11
SUN=1.98847e30
G=6.67430e-11
K=4.74047


def save(out,name,columns,rows):
    with (out/(name+".csv")).open("x",encoding="utf-8",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow(columns.split())
        for row in rows:
            w.writerow([f"{v:.12g}" if isinstance(v,(np.floating,float)) else v for v in row])


def read(root,name):
    content=(Path(root)/name).read_bytes().replace(b"\r\n",b"\n")
    if hashlib.sha256(content).hexdigest()!=DIGEST[name]:
        raise ValueError("Input version mismatch in "+name)
    return list(csv.DictReader(content.decode("utf-8").splitlines()))


def key(d):
    if "gaia_a" in d:
        return int(d["gaia_a"]),int(d["gaia_b"])
    return int(d["source_id_A"]),int(d["source_id_B"])


def triad(ra,dec):
    # East, north, away from the observer.
    a,d=map(radians,(ra,dec))
    return np.array([[-sin(a),cos(a),0.],[-cos(a)*sin(d),-sin(a)*sin(d),cos(d)],
                     [cos(a)*cos(d),sin(a)*cos(d),sin(d)]])


@dataclass
class Record:
    i: int
    clean: dict
    gaia: dict
    raw: dict
    corrected: dict

    def __post_init__(self):
        t=self.gaia
        p=np.array([float(t["parallax_"+k]) for k in "ab"])
        sig=np.array([float(t["parallax_error_"+k]) for k in "ab"])
        assert np.all(p>0) and np.all(sig>0)
        self.dist=1000/p
        self.d=self.dist.mean()
        self.sd=np.linalg.norm(1000*sig/p**2)/2
        self.basis=np.stack([triad(float(t["ra_"+k]),float(t["dec_"+k])) for k in "ab"])
        x,y=self.basis[:,2]
        self.great=atan2(np.linalg.norm(np.cross(x,y)),x @ y)
        da=radians(float(t["ra_b"])-float(t["ra_a"]))
        d1,d2=map(radians,[float(t["dec_a"]),float(t["dec_b"])])
        assert abs(da)<pi
        self.angle=hypot(da*cos((d1+d2)/2),d2-d1)
        self.s=self.d*PC*self.angle
        self.frac=self.sd/self.d
        self.code=max(.05,self.frac/self.angle)
        self.propagated=max(.05,self.frac)
        self.mass=np.array([float(self.clean["mass_"+k] or 1) for k in "ab"])
        self.archive_mass=np.array([float(self.corrected["M_"+k+"[Msun]"]) for k in "AB"])
        self.flame=np.array([float(self.gaia["mass_flame_"+k] or v)
                             for k,v in zip("ab",self.archive_mass)])
        self.pm=np.array([float(t["pm"+k+"_b"])-float(t["pm"+k+"_a"]) for k in ["ra","dec"]])
        self.pmerr=np.array([[float(t["pm"+k+"_error_"+a]) for a in "ab"] for k in ["ra","dec"]])
        self.pmcode=np.linalg.norm(self.pmerr)/2
        self.rv=float(self.clean["vr_kms"])
        self.rverr=float(self.clean["vr_sigma_kms"])
        assert self.rv==float(self.gaia["rv_diff"])
        assert self.rverr==float(self.gaia["rv_sigma"])
        assert min(self.mass)>0 and min(self.flame)>0 and self.rverr>0


def catalog(root):
    a,b,c,d=[read(root,name) for name in DIGEST]
    assert [len(a),len(b),len(c),len(d)]==[36,36,75,75]
    for source in (a,b,c,d):
        assert len(set(map(key,source)))==len(source)
    assert set(map(key,a))==set(map(key,b))
    assert list(map(key,c))==list(map(key,d))
    by_id={key(t):t for t in b}
    result=[]
    for r in a:
        i=int(r["chae_id"])
        g=by_id[key(r)]
        assert i==int(g["chae_id"]) and key(c[i-1])==key(d[i-1])==key(r)
        result.append(Record(i,r,g,c[i-1],d[i-1]))
    assert len({x for t in a for x in key(t)})==72
    return result
