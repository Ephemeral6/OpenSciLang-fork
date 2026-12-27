"""Print a geometric grid g_k = r - d_k, d_0 = r - g_lo, d_{k+1} = 0.8 d_k, until d < 1e-4.
Usage: python geo.py r g_lo part nparts"""
import sys
r, lo, part, n = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
d, gs = r - lo, []
while d >= 1e-4:
    gs.append(round(r - d, 6)); d *= 0.8
gs.append(round(r - 1e-4, 6))
print(' '.join(f"{g}" for g in gs[part::n]))
