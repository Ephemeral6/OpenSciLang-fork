"""Input validation for case G, snapshot 00137. No original fields are written."""
import csv
import gzip
from pathlib import Path
import struct
import sys

import numpy as np

from source import digest, GRID, FIELD

HERE = Path(__file__).resolve().parent.parent
PROFILE = "stat_new/Pipe_profiles_Retau12000.dat"
N = 18432
M = 1024
RE = 12054.5
HASH = {GRID: "6a031d5af525347b52a9c965e393bec023a379c5134b61e068ea9203354777ca",
        FIELD: "67e283de07536c3bf582172c6cf3820e570d0780a29d2d405033107f8356e5a9",
        "G.gz":"478eb586ea69a3f39624bfead766599194ec65cc035c9ad87ce92786a3818a1d",
        PROFILE:"959fc0658232b929e3b0a08780cd8736e23d2380fbf38b0aca4f2c6369be44ef"}


def save(path, rows):
    with path.open("w",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(plane, dns):
    for name in (GRID, FIELD):
        assert digest(plane/name) == HASH[name]
    assert digest(dns/PROFILE) == HASH[PROFILE]
    grid = np.loadtxt(plane/GRID)
    assert np.array_equal(grid[:,0], np.arange(1,M+1))
    faces = np.r_[grid[:,1],1.]
    centers = grid[:,2]
    assert np.max(abs(centers-(faces[1:]+faces[:-1])/2)) < 2e-14
    assert np.all(np.diff(faces)>0)
    weights = np.diff(faces**2)[::-1]
    y = RE*(1-centers[::-1])
    p = np.loadtxt(dns/PROFILE,comments="%")
    assert len(p)==M-1 and np.max(abs(y[:-1]-p[:,0])) < .08
    length = 8*(N+1)*M
    with gzip.open(plane/FIELD,"rb") as f:
        assert struct.unpack("<7i",f.read(28)) == (16,N+1,M,1,1,16,length)
        a = np.frombuffer(f.read(length),dtype="<f8").reshape(M,N+1)
        assert struct.unpack("<i",f.read(4))[0] == length and f.read(1) == b""
        assert np.array_equal(a[:,0],a[:,-1]) and np.isfinite(a).all()
    return y, weights, a[::-1,:N], p


def line(shell):
    file = shell/"G.gz"
    assert digest(file)==HASH["G.gz"]
    with gzip.open(file,"rb") as f:
        assert struct.unpack("<7i", f.read(28))==(16,N+1,1,N,1,16,-2147483639)
        x = np.frombuffer(f.read(8*(N+1)*3),dtype="<f8").reshape(3,N+1)
        assert np.array_equal(x[:,0],x[:,-1])
    return x[:,:N]
