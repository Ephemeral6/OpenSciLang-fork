# Independent checks for legacy-133c870bfa49 (own code; the record's attached program was not run).
# Source: Anastasio & Marchesiello, Vibration 2020, 3(2):132-148, Eqs.(5),(6),(11),(13), Table 3.
import numpy as np
from math import pi, tanh, sin, cos
# (a) periods of the two in-well linear frequencies (from wells.py output)
for f in (11.614597, 8.598280):
    print(f"f = {f:.4f} Hz -> period {1e3/f:.2f} ms")
# (b) Eq.(5) damping force with Table 3: fd(z-*)=0.33 N, fd(0)=0.67 N, fd(z+*)=0.66 N, ks=1.07, c=2.02 N s/m, vt=1.5e-2 m/s
ks, c, vt = 1.07, 2.02, 1.5e-2
def D(fd, v):
    r = v/vt
    return fd*tanh(4*r) + (ks-1)*fd*r/(0.25*r*r+0.75)**2 + c*v
v = 0.015
Dm, Dp = D(0.33, v), D(0.66, v)
print(f"D(z-*, v=+0.015) = {Dm:.10f} N, D(z+*, v=+0.015) = {Dp:.10f} N, difference = {Dp-Dm:.10f} N")
print("closed form 0.33*(tanh 4 + 0.07) =", 0.33*(tanh(4)+0.07))
# (c) Eq.(11) S = integral z df per drive cycle, f = f0 sin(w(t-t0)); continuous closed forms
f0, A, B, nu, t0, fs = 1.3, 2e-3, 1e-3, 9.0, 0.017, 512.0
w = 2*pi*nu
S1 = pi*f0*A
print(f"continuous: pi f0 A = {S1:.12f} J; B sin(th/2) windows: {S1-4*f0*B/3:.12f}, {S1+4*f0*B/3:.12f} J")
def windows(zfun, ncyc=2):
    out = []
    for k in range(ncyc):
        ta, tb = t0 + k/nu, t0 + (k+1)/nu
        ts = np.arange(np.ceil(ta*fs), np.floor(tb*fs)+1)/fs
        ts = ts[(ts > ta) & (ts < tb)]
        tgrid = np.concatenate([[ta], ts, [tb]])
        # z sampled at 512 Hz; endpoint values linearly interpolated between neighbouring samples
        tall = np.arange(0, 1.0, 1/fs); zall = zfun(tall)
        z = np.interp(tgrid, tall, zall)
        f = f0*np.sin(w*(tgrid-t0))                    # analytic forcing at the grid times
        out.append(float(np.sum(0.5*(z[1:]+z[:-1])*np.diff(f))))  # trapezoid of z df
    return out
th = lambda t: w*(t-t0)
cases = {
    "A cos th":                    lambda t: A*np.cos(th(t)),
    "A cos th + 0.5A sin 2th + 0.3A cos 3th": lambda t: A*np.cos(th(t)) + 0.5*A*np.sin(2*th(t)) + 0.3*A*np.cos(3*th(t)),
    "A cos th + B sin(th/2)":      lambda t: A*np.cos(th(t)) + B*np.sin(th(t)/2),
    "A cos th + B cos(th/2)":      lambda t: A*np.cos(th(t)) + B*np.cos(th(t)/2),
    "negative control A sin th":   lambda t: A*np.sin(th(t)),
}
for name, zf in cases.items():
    print(f"512 Hz sampled, 2 windows, {name}: " + ", ".join(f"{s:.9f}" for s in windows(zf)) + " J")
