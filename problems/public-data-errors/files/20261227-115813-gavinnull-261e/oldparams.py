# Recompute cell volumes with the pre-revision parameters substituted by hand from the
# COD revision comments (see vcheck_out.txt), and compare with the current _cell_volume.
# Usage: python -I oldparams.py
import math

def vol(a, b, c, al, be, ga):
    ca, cb, cg = (math.cos(math.radians(x)) for x in (al, be, ga))
    return a*b*c*math.sqrt(1 - ca*ca - cb*cb - cg*cg + 2*ca*cb*cg)

# id, V_rep (current _cell_volume), old cell (a, b, c, al, be, ga), what was substituted
cases = [
    ('2000652', 535.72, (8.3806, 8.3806, 8.3806, 65.527, 90, 90), "beta, gamma: '65.527(3)' -> old '90'"),
    ('2000783', 17759.0, (21.817, 30.658, 30.658, 90, 90, 120), "gamma old '120'; b old '30.658(5)'"),
    ('7126703', 1271.1, (11.2073, 9.594, 11.9682, 90, 98.963, 90), 'b old 9.5940'),
    ('9007797', 378.875, (5.145, 5.145, 16.527, 90, 90, 120), "gamma old '120'"),
    ('6000773', 1912.6, (17.356, 3.528, 31.285, 90, 93.23, 90), "c old '31.285'"),
    ('2310990', 97.293, (4.038, 4.038, 6.89, 90, 90, 120), 'old a = b = 4.038, c = 6.89'),
    ('5910153', 56.661, (4.86, 4.86, 2.77, 90, 90, 120),
     "comment names _cell_length_c '120'->'90'; gamma=120 substituted as a hypothesis"),
]
for cid, vrep, cell, note in cases:
    v = vol(*cell)
    print('%s V_old=%.3f V_rep=%s reldiff=%.1e  (%s)' % (cid, v, vrep, abs(vrep / v - 1), note))
