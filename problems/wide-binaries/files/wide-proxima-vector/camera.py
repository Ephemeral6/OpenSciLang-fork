"""Infer Fig. 2 camera from frame grid only. No orbit points used in fit."""
import numpy as np
from scipy.optimize import least_squares


def frame(extents):
    xl, xh, yl, yh, zl, zh = extents
    v = [-10., -5., 0., 5.]
    a = [[[x, yh, zl], [x, yl, zl], [x, yl, zh]] for x in v]
    b = [[[xh, y, zh], [xh, y, zl], [xl, y, zl]] for y in v]
    c = [[[xl, yl, z], [xh, yl, z], [xh, yh, z]] for z in v]
    return np.array([a, b, c]).reshape(-1, 3)


def project(p, xyz):
    M = np.r_[p[:11], 1.].reshape(3, 4)
    image = np.asarray(xyz) @ M[:, :3].T + M[:, 3]
    assert np.all(image[..., 2] > 0)
    return image[..., :2]/image[..., 2:3]


def fit(grid):
    obs = grid.reshape(-1, 2)
    def error(p):
        return (project(p, frame(p[11:]))-obs).ravel()
    # Only initialization uses a common range on all axes.
    fits = []
    for lo, hi in [(-12, 8), (-13, 10), (-11, 7)]:
        bounds = [lo, hi]*3
        xyz = frame(bounds)
        start = np.linalg.lstsq(np.c_[xyz, np.ones(len(xyz))], obs, rcond=None)[0]
        p0 = np.r_[start.T.ravel(), np.zeros(3), bounds]
        opt = least_squares(error, p0, x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13)
        assert opt.success and np.linalg.matrix_rank(opt.jac) == len(p0)
        fits.append(opt.x)
    assert np.max(np.ptp(fits, axis=0)) < 1e-5
    return fits[0], error(fits[0]).reshape(-1, 2)
