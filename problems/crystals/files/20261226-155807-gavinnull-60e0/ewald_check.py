"""Cross-check of small periods with the topic tool's 3D Ewald sums (problems/crystals/tools/crystal.py).
usage (repository root): python -I ewald_check.py problems/crystals/tools/crystal.py"""
import importlib.util
import math
import sys
from fractions import Fraction as F

spec = importlib.util.spec_from_file_location('crystal', sys.argv[1])
crystal = importlib.util.module_from_spec(spec)
spec.loader.exec_module(crystal)


def cell_moments(heights, signs, layers):
    """Repeat the step sequence until `layers` layers; requires zero net drift mod 3."""
    P = len(heights)
    lab, z, rows = 0, F(0), []
    for t in range(layers):
        rows.append((lab % 3, z))
        z += heights[t % P]
        lab += signs[t % P]
    assert lab % 3 == 0
    Hc = float(z)
    a = 0.96
    cell = [[a, 0.0, 0.0], [a / 2, a * math.sqrt(3) / 2, 0.0], [0.0, 0.0, Hc]]
    atoms = [[L / 3, L / 3, float(zz) / Hc] for L, zz in rows]
    m12, m6 = crystal.sums(cell, atoms)
    return m6, m12


for N, b, rho in ((5, F(5401, 10000), F(7, 5)), (7, F(5401, 10000), F(7, 5))):
    h = [b, b] + [rho * b] * (N - 2)
    s = [1, 1] + [(-1) ** (j + 1) for j in range(2, N)]
    o6, o12 = cell_moments(h, s, 3 * N)
    a6, a12 = cell_moments(h + h, [(-1) ** j for j in range(2 * N)], 2 * N)
    d = a6 * a6 / a12 - o6 * o6 / o12
    print('N=%d b=%s rho=%s  alt M6=%.12f M12=%.12f  orig M6=%.12f M12=%.12f  delta=%.13e' % (N, b, rho, a6, a12, o6, o12, d))
