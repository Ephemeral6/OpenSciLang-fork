"""Choose B_F half-widths: scale each by sqrt(t / rise_k) (rises measured on the
eps=1.07 box faces, numerical) and bisect on t with the rigorous bf_cert.py."""
import subprocess, json, sys, math
old = dict(da=0.03852, db=0.07704, dm=0.02675, dh=0.00963, dpx=0.00963, dpy=0.006848)
rise = dict(da=0.0343, db=0.0231, dm=0.0220, dh=0.0084, dpx=0.0029, dpy=0.0071)
PY = sys.executable


def run(t, save=False):
    dd = ['%.5f' % (old[k] * math.sqrt(t / rise[k])) for k in ['da', 'db', 'dm', 'dh', 'dpx', 'dpy']]
    out = subprocess.run([PY, 'bf_cert.py', '1.0'] + dd, capture_output=True, text=True).stdout
    return ('\nVALID' in out), dd, out


lo, hi = 0.002, 0.05
for _ in range(14):
    mid = 0.5 * (lo + hi)
    ok, dd, out = run(mid)
    if ok:
        lo = mid
    else:
        hi = mid
ok, dd, out = run(lo)
print('t =', lo, 'halfwidths', dd)
print(out)
