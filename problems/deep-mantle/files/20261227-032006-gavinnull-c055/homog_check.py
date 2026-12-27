"""Positive control for the VS perturbation path of tide_vs.py: homogeneous, nearly
incompressible, self-gravitating sphere (VP = 400 km/s). Analytic (incompressible):
h2 = (5/2)/(1+z), k2 = (3/2)/(1+z), z = 19 mu/(2 rho g a); d/d lnVS = 2 d/d ln mu.
Usage: python homog_check.py
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import love as L

rho, vp, vs = 5.515, 400.0, 4.258     # g/cm3, km/s


def run(e):
    m = L.Model(L.homog(rho, vp, vs))
    for s in m.segs:
        s['vs'] = s['vs']*(1 + e)
    o = L.love(m)
    return o['h'], o['k']


h, k = run(0)
mu = rho*1e3*(vs*1e3)**2
g = L.G_SI*4/3*np.pi*rho*1e3*L.A
z = 19*mu/(2*rho*1e3*g*L.A)
print('h2 %.8f analytic %.8f | k2 %.8f analytic %.8f' % (h, 2.5/(1+z), k, 1.5/(1+z)))
e = 1e-4
hp, kp = run(e)
hm, km = run(-e)
print('dh2/dlnVS %.8f analytic %.8f | dk2/dlnVS %.8f analytic %.8f'
      % ((hp-hm)/(2*e), -5*z/(1+z)**2, (kp-km)/(2*e), -3*z/(1+z)**2))
