"""Triangulate Fig. 1 and Fig. 2 at each labeled time, without orbit fitting."""
from pathlib import Path
import sys

import numpy as np

from camera import fit, project
from space import K, SUN_AB, TIMES, rays, sky, write


def locate(params, points, perspective, origin=SUN_AB):
    n = rays(points)
    H = np.r_[params[:11], 1.].reshape(3, 4)
    line = H[None, :2, :]-perspective[:, :, None]*H[None, 2:, :]
    slope = np.einsum("ijk,ik->ij", line[:, :, :3], n)
    intercept = -(line[:, :, :3] @ origin) + line[:, :, 3]
    denom = np.sum(slope**2, axis=1)
    assert np.min(denom) > 0
    distance = -np.sum(slope*intercept, axis=1)/denom
    assert np.all(distance > 0)
    pos = distance[:, None]*n-origin
    return pos


def simulate(data, count=128):
    rng = np.random.default_rng(904181)
    for rep in range(count+1):
        a = float(rep > 0)
        def perturb(key, size):
            return data[key]+a*size*rng.uniform(-1, 1, data[key].shape)
        p, err = fit(perturb("grid", .005))
        points = perturb("sky", .001)
        pic = perturb("perspective", .005)
        origin = SUN_AB*(1+a*rng.uniform(-.002, .002))
        pos = locate(p, points, pic, origin)
        delta = pos[1, 1]-pos[0, 1]
        yield dict(rep=rep, grid_max=np.max(abs(err)), y0_kau=pos[0, 1], y40_kau=pos[1, 1],
                   secant_kms=K*delta/40, max_image_error=np.max(abs(project(p, pos)-pic)))


def main(folder, out):
    data = np.load(folder/"plots.npz")
    params = fit(data["grid"])[0]
    pos = locate(params, data["sky"], data["perspective"])
    assert np.max(abs(sky(pos)-data["sky"])) < 1e-11
    # Test on fresh points, then change the pairing of the two projections.
    trial = np.random.default_rng(91288).uniform(-6, 6, size=(400, 3))
    restored = locate(params, sky(trial), project(params, trial))
    assert np.max(abs(trial-restored)) < 1e-9
    other = np.roll(data["perspective"], 1, axis=0)
    mismatch = project(params, locate(params, data["sky"], other))-other
    assert np.sqrt(np.mean(mismatch**2)) > 1
    rows = []
    for t, x, b in zip(TIMES, pos, mismatch):
        rows.append(dict(t_kyr=t, X_kau=x[0], Y_kau=x[1], Z_kau=x[2],
                         unpaired_dx=b[0], unpaired_dy=b[1]))
    write(out/"triangulated.csv", rows)
    stress = list(simulate(data))
    assert all(v["y0_kau"] < 0 and v["secant_kms"] < 0 for v in stress)
    write(out/"stress.csv", stress)
    print(stress[0])
    for key in ("y0_kau", "y40_kau", "secant_kms"):
        print(key, min(x[key] for x in stress), max(x[key] for x in stress))
    print("test", np.max(abs(trial-restored)), np.sqrt(np.mean(mismatch**2)))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
