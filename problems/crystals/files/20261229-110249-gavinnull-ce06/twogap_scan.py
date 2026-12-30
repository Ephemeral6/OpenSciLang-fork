# How far do the same estimates reach?  Bisection on one parameter at a time
# (others at the paper's values a0=0.855, bmax=1.032, L=0.62, U=0.90), with
# 24 slabs and 256 cells.  "pass" = twogap_cert.py proves cS>0 and cD>0 in
# every slab (enough for the inequality and its equality case).
# usage: python3 twogap_scan.py
import subprocess, sys, re

BASE = {"a0": 0.855, "bmax": 1.032, "L": 0.62, "U": 0.90}
NS = 24


def run(par):
    args = [sys.executable, "twogap_cert.py", "256", repr(par["a0"]), repr(par["bmax"]),
            repr(par["L"]), repr(par["U"]), str(NS)]
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode != 0:
        return False, "error: " + p.stderr.strip().splitlines()[-1]
    m = re.search(r"min over slabs: cS >= (\S+), cD >= (\S+)", p.stdout)
    # strings are outward-rounded (down) lower bounds printed by twogap_cert.py
    cs, cd = m.group(1), m.group(2)
    return (float(cs) > 0 and float(cd) > 0), "cS>=%s cD>=%s" % (cs, cd)


ok, msg = run(BASE)
print("paper values, %d slabs: pass=%s %s" % (NS, ok, msg))
for key, good, bad in [("bmax", 1.032, 1.40), ("U", 0.90, 1.60), ("L", 0.62, 0.30), ("a0", 0.855, 0.50)]:
    lo, hi = good, bad
    for _ in range(14):
        mid = (lo + hi) / 2
        par = dict(BASE); par[key] = mid
        ok, msg = run(par)
        if ok:
            lo = mid
        else:
            hi = mid
    par = dict(BASE); par[key] = lo; okl, ml = run(par)
    par[key] = hi; okh, mh = run(par)
    # print the exact tested endpoints (repr), not rounded ones
    print("%-5s passes at %r (%s); fails at %r (%s)" % (key, lo, ml, hi, mh))
