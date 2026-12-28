"""S2-weighted fixed-A (11.5) fit on B-E. sigma_i^2 = s^2/(T u_tau/R) + 0.004^2, s=0.125 (793e S2);
also with 793e's rounded S2 table values. Usage: python -I s2.py README.txt"""
import sys, re
import numpy as np
T = {}
for line in open(sys.argv[1], encoding="utf-8"):
    m = re.match(r"\s+([B-G])\s+2024", line)
    if m:
        T[m.group(1)] = float(line.split()[-1])
print("T u_tau/R from README:", T)
Re = np.array([495.6, 1132.2, 1972.0, 3026.8, 6006.4, 12054.5])
P = np.array([7.423427, 7.972776, 8.386721, 8.699682, 9.092026, 9.404006])
for lab, sig in [("formula", np.sqrt(0.125**2 / np.array([T[k] for k in "BCDE"]) + 0.004**2)),
                 ("793e rounded table", np.array([0.010, 0.018, 0.019, 0.024]))]:
    w = 1 / sig**2
    g = Re[:4] ** -0.25
    c = np.sum(w * (11.5 - P[:4]) * g) / np.sum(w * g * g)
    e = P[4:] - (11.5 - c * Re[4:] ** -0.25)
    print("%s sigma=%s c=%.4f eF=%+.4f eG=%+.4f" % (lab, np.round(sig, 4), c, e[0], e[1]))
