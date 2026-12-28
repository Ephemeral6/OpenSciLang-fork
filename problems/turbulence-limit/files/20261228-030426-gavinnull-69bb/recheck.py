"""Independent recheck: near-wall peak of <u_z'^2>/u_tau^2 (Rome pipe DNS, stat_new, column 4)
and B-E -> F,G hold-out fits with the -1/4 law at fixed asymptote A, two-parameter -1/4 law and log law.
Usage: python -I recheck.py DATA_DIR"""
import sys, os
import numpy as np

D = sys.argv[1]
CASES = [("B", 500, 495.6), ("C", 1140, 1132.2), ("D", 2000, 1972.0),
         ("E", 3000, 3026.8), ("F", 6000, 6006.4), ("G", 12000, 12054.5)]
HDR = {}

def load(tag):
    fn = os.path.join(D, "Pipe_profiles_Retau%d.dat" % tag)
    rows = []
    for line in open(fn):
        s = line.strip()
        if not s:
            continue
        if s.startswith("%"):
            if "Friction Reynolds" in s:
                HDR[tag] = float(s.split("=")[1])
            continue
        rows.append([float(v) for v in s.split()])
    a = np.array(rows)
    return a[:, 0], a[:, 3]

def peak(y, v, lo=5.0, hi=40.0):
    idx = np.where((y >= lo) & (y <= hi))[0]
    i = idx[np.argmax(v[idx])]
    if i == idx[0] or i == idx[-1]:
        raise RuntimeError("peak at window edge")
    # quadratic through (y[i-1],v[i-1]),(y[i],v[i]),(y[i+1],v[i+1]) on non-uniform grid
    c2, c1, c0 = np.polyfit(y[i-1:i+2], v[i-1:i+2], 2)
    if c2 >= 0:
        raise RuntimeError("not concave")
    yp = -c1 / (2 * c2)
    return yp, c0 + c1 * yp + c2 * yp * yp, y[i], v[i]

def fit_fixedA(x, P, A, w=None):
    w = np.ones_like(x) if w is None else w
    g = x ** -0.25
    return np.sum(w * (A - P) * g) / np.sum(w * g * g)

def fit_lin(f, P, w=None):
    w = np.ones_like(f) if w is None else w
    M = np.vstack([np.ones_like(f), f]).T * np.sqrt(w)[:, None]
    return np.linalg.lstsq(M, P * np.sqrt(w), rcond=None)[0]

def run(Re, P, label):
    xt, Pt = Re[:4], P[:4]
    xo, Po = Re[4:], P[4:]
    print("--- %s ---" % label)
    out = {}
    for A in [11.0, 11.3, 11.5, 12.1, 12.5]:
        c = fit_fixedA(xt, Pt, A)
        r = Pt - (A - c * xt ** -0.25)
        e = Po - (A - c * xo ** -0.25)
        print("fixedA A=%.1f c=%.4f trainRMS=%.4f resid=%s eF=%+.4f eG=%+.4f MAE=%.4f"
              % (A, c, np.sqrt(np.mean(r ** 2)), np.round(r, 3), e[0], e[1], np.mean(abs(e))))
        out[A] = (c, e)
    a, b = fit_lin(np.log(xt), Pt)
    r = Pt - (a + b * np.log(xt)); e = Po - (a + b * np.log(xo))
    print("log a=%.4f b=%.5f trainRMS=%.4f eF=%+.4f eG=%+.4f MAE=%.4f"
          % (a, b, np.sqrt(np.mean(r ** 2)), e[0], e[1], np.mean(abs(e))))
    A2, mc = fit_lin(xt ** -0.25, Pt)
    c2 = -mc
    r = Pt - (A2 - c2 * xt ** -0.25); e = Po - (A2 - c2 * xo ** -0.25)
    print("m1/4 2par A=%.4f c=%.4f trainRMS=%.4f eF=%+.4f eG=%+.4f MAE=%.4f"
          % (A2, c2, np.sqrt(np.mean(r ** 2)), e[0], e[1], np.mean(abs(e))))
    # S2-weighted fixed-A variant: see s2.py
    return out

pk = []
for name, tag, re in CASES:
    y, v = load(tag)
    yp, Pp, yg, vg = peak(y, v)
    pk.append(Pp)
    print("%s file=Retau%d Re_table=%.1f Re_header=%.1f y+peak=%.4f P=%.6f grid y+=%.4f grid P=%.6f"
          % (name, tag, re, HDR[tag], yp, Pp, yg, vg))
P = np.array(pk)
Re_tab = np.array([c[2] for c in CASES])
Re_hdr = np.array([HDR[c[1]] for c in CASES])
out = run(Re_tab, P, "README table Re_tau")
run(Re_hdr, P, "file-header Re_tau (sensitivity)")

# window sensitivity of the peak itself
for lo, hi in [(3, 50), (8, 30)]:
    print("window %g-%g:" % (lo, hi), [round(peak(*load(c[1]), lo, hi)[1], 6) for c in CASES])

# controls
xt = Re_tab[:4]
Ps = 11.5 - 20.0 * xt ** -0.25
print("synthetic A=11.5 c=20 -> c=%.10f" % fit_fixedA(xt, Ps, 11.5))
c1 = fit_fixedA(xt, P[:4], 11.5); c2 = fit_fixedA(2 * xt, P[:4], 11.5)
pr1 = 11.5 - c1 * Re_tab[4:] ** -0.25; pr2 = 11.5 - c2 * (2 * Re_tab[4:]) ** -0.25
print("diameter misuse: c ratio=%.6f (2^0.25=%.6f), max pred diff=%.2e" % (c2 / c1, 2 ** 0.25, np.max(abs(pr1 - pr2))))
print("external-constant shift c(1-2^-1/4)Re^-1/4 with c=%.4f: F=%.4f G=%.4f"
      % (c1, c1 * (1 - 2 ** -0.25) * Re_tab[4] ** -0.25, c1 * (1 - 2 ** -0.25) * Re_tab[5] ** -0.25))
# log-law generated data fitted with fixed A=11.5
al, bl = fit_lin(np.log(xt), P[:4])
Pl = al + bl * np.log(xt)
cl = fit_fixedA(xt, Pl, 11.5)
print("log-generated data, fixedA 11.5 train RMS=%.4f" % np.sqrt(np.mean((Pl - (11.5 - cl * xt ** -0.25)) ** 2)))
