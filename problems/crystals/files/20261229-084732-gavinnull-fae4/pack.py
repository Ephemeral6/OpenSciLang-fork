"""Pack the output of construct.py into exact integer form (the canonical attachment).

Each direction u is stored by its stereographic coordinates rounded to multiples of 2^-24:
pole +1 (projection from the south pole, u_z >= 0) or -1 (from the north pole). The exact unit vector is
  (2 X S, 2 Y S, pole (S^2 - X^2 - Y^2)) / (S^2 + X^2 + Y^2),  S = 2^24.
Points are listed in slot order; 'count' gives the number of points of each slot of verify_pts.py.
usage: python pack.py full.npz nslots packed.npz
"""
import sys
import numpy as np

z = np.load(sys.argv[1]); U = z['U']; SID = z['SID']; nslots = int(sys.argv[2])
assert np.all(np.diff(SID) >= 0)
S = float(1 << 24)
pole = np.where(U[:, 2] >= 0, 1, -1).astype(np.int8)
den = 1 + pole*U[:, 2]
X = np.rint(U[:, 0]/den*S).astype(np.int32); Y = np.rint(U[:, 1]/den*S).astype(np.int32)
count = np.bincount(SID, minlength=nslots).astype(np.int32)
np.savez_compressed(sys.argv[3], X=X, Y=Y, pole=pole, count=count)
print(len(U), 'points packed; max |X|,|Y| =', int(np.abs(X).max()), int(np.abs(Y).max()))
