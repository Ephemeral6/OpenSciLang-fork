"""Store only integer stereographic directions, in order of the enclosed lower radii."""
from pathlib import Path
import sys

import numpy as np


def pack(source, target):
    a = np.fromfile(source,dtype="<f8").reshape(-1,5)
    assert np.all(np.diff(a[:,0])>=0)
    u = a[:,2:]
    assert np.all(np.abs(np.linalg.norm(u,axis=1)-1)<1e-10)
    p = np.where(u[:,2]>=0,1,-1).astype(np.int8)
    x = np.rint((2**24)*u[:,0]/(1+np.abs(u[:,2]))).astype("<i4")
    y = np.rint((2**24)*u[:,1]/(1+np.abs(u[:,2]))).astype("<i4")
    np.savez_compressed(target, X=x, Y=y, pole=p)
    print(len(x),"points,",Path(target).stat().st_size,"bytes")


if __name__=="__main__":
    pack(*sys.argv[1:])
