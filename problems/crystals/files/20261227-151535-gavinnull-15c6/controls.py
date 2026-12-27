"""Float rebuild of 2c6a's two control rows: HCP c/a=1.632763305 with nearest neighbour d(1+1e-6),
optional equal radial shift c, keep points with new radius <= 14; sum V."""
import math
import numpy as np
from relax import hcp_points

b = 1.632763305; g = b / 2; d = 0.971182
nn_unit = math.sqrt(1 / 3 + g * g)
for c in (0.0, 0.0117):
    a = d * (1 + 1e-6) / nn_unit
    P = hcp_points(16, a, g * a)
    r = np.linalg.norm(P, axis=1) + c
    r = r[r <= 14]
    print(f"c={c}: N={len(r)} S={math.fsum(r**-12 - 2*r**-6):.9f}")
