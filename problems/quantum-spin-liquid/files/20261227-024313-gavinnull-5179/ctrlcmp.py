"""Compare union of sector spectra (C code, Cullum-Willoughby filtered) with the unsymmetrized reference.
E sectors count twice. Each sector keeps its lowest NKEEP levels, so the union is complete only below
W = min over sectors of the highest kept level; the multiset comparison uses the window E <= min(W, top reference).
Usage: python ctrlcmp.py ctrl LX [NKEEP=4]"""
import glob
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cw import good_ritz

d, LX = sys.argv[1], sys.argv[2]
nkeep = int(sys.argv[3]) if len(sys.argv) > 3 else 4
ref = np.array([float(x) for x in open(os.path.join(d, f"r{LX}.txt")).read().split("E:")[1].split()])
union, tops = [], []
eplus, eminus = {}, {}
print(f"4x{LX}: sector spectra (lowest {nkeep} Cullum-Willoughby values with residual estimate < 1e-8)")
for fn in sorted(glob.glob(os.path.join(d, f"[ae]{LX}_*_g*.ab"))):
    with open(fn) as f:
        f.readline()
        ab = np.loadtxt(f, ndmin=2)
    vals = [e for e, r in good_ritz(ab[:, 0], ab[:, 1], nkeep=nkeep) if r < 1e-8]
    base = os.path.basename(fn)
    lab = base.split("_g")[0]
    print(f"  {lab:18s} m={len(ab):3d} " + " ".join(f"{e:.10f}" for e in vals))
    if base.startswith("e"):
        parts = lab.split("_")
        (eplus if parts[1] == "1" else eminus)[tuple(parts[2:4])] = vals
        if parts[1] == "1":
            union += vals * 2
            if len(vals) == nkeep:
                tops.append(vals[-1])
    else:
        union += vals
        if len(vals) == nkeep:
            tops.append(vals[-1])
union = np.sort(union)
W = min(tops) if tops else np.inf
emax = min(W, ref[-1])
u = union[union <= emax + 1e-9]
r = ref[ref <= emax + 1e-9]
print(f"  reference: lowest {len(ref)} levels up to {ref[-1]:.10f}; lowest highest-kept sector level W = {W:.10f}")
print(f"  window E <= {emax:.10f}: {len(r)} reference levels, {len(u)} sector levels (E counted twice)")
if len(u) == len(r):
    print(f"  sorted one-to-one comparison in the window: max |diff| {np.max(np.abs(u - r)):.2e}")
else:
    print("  counts differ in the window; sector levels (with multiplicity) vs reference levels:")
    left = list(r)
    for e in u:
        k = int(np.argmin(np.abs(np.array(left) - e))) if left else -1
        if k >= 0 and abs(left[k] - e) < 1e-8:
            left.pop(k)
        else:
            print(f"    sector level {e:.10f} has no further reference copy (reference copies of it: "
                  f"{int(np.sum(np.abs(r - e) < 1e-8))}, sector copies: {int(np.sum(np.abs(u - e) < 1e-8))})")
    print(f"    reference levels without a sector partner: {len(left)}")
    ud = [e for i, e in enumerate(u) if i == 0 or e - u[i - 1] > 1e-8]
    rd = [e for i, e in enumerate(r) if i == 0 or e - r[i - 1] > 1e-8]
    if len(ud) == len(rd):
        print(f"  distinct levels in the window: {len(ud)} = {len(rd)}, max |diff| {np.max(np.abs(np.array(ud) - np.array(rd))):.2e}")
near = max(np.min(np.abs(ref - e)) for e in union[union <= ref[-1] + 1e-9])
print(f"  every sector level below the top reference level to its nearest reference level: max |diff| {near:.2e}")
dE, unp = 0.0, 0
for k in eplus:
    if k in eminus:
        b = np.array(eminus[k])
        for a in eplus[k]:
            x = np.min(np.abs(b - a))
            if x < 1e-6:
                dE = max(dE, x)
            else:
                unp += 1
print(f"  E sectors, R_y=+1 vs -1: max difference of levels present in both {dE:.2e}; levels kept in only one: {unp}")
