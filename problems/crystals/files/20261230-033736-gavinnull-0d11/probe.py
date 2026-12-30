"""Growth of the cover6.py box bound around the relaxed-HCP step and the square-chart FCC step.
Prints: name, half-width r of a cubic box (all six coordinates), bound, status (1 = excluded),
nominal threshold, |G_j|.  Run in the directory of cover6.py:  python3 probe.py
"""
import numpy as np, cover6 as c, math
aH = 0.971273861 ** 2; hH = 0.971273861 * 1.632763 / 2
aF = 0.971233695 ** 2
def X(a,b,cc,s,t,h):
    m=0.5*(a+b-cc); z=h*h
    sq=lambda x,y:a*x*x+b*y*y+2*m*x*y+z
    return np.array([a,b,cc,sq(s,t),sq(s-1,t),sq(s,t-1)])
for name,x in (("HCP",X(aH,aH,aH,1/3,1/3,hH)),("FCC",X(aF,aF,2*aF,.5,.5,math.sqrt(aF/2)))):
    for r in (0, 1/512, 1/256, 1/128, 1/64, 1/32):
        x0 = np.round(x*2**12)/2**12
        lo = (x0 - r)[None,:]; hi = (x0 + r)[None,:]
        st, ub, thr, G, rr = c.evaluate(lo, hi)
        print(name, r, round(float(ub[0]),5), st[0], thr[0], np.round(G[0],3).tolist(), flush=True)
