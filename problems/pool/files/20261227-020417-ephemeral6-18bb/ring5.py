"""Giant-planets-only ring reference (Sun+J+S+U+N), scipy quad. Usage: python ring5.py"""
import math
from scipy.integrate import quad
GMs=132712440041.279419; AU=149597870.700; JY=365.25*86400
K0=4*math.pi**2*AU**3/(GMs*JY**2)
m=[g/GMs for g in (126712764.1,37940584.8418,5794556.4,6836527.10058)]
a=[5.20248,9.54150,19.18798,30.06953]
def ring(ap,aq):
    v,_=quad(lambda p:(ap-aq*math.cos(p))/(ap*ap+aq*aq-2*ap*aq*math.cos(p))**1.5,0,math.pi,epsabs=1e-14,limit=400)
    return ap*ap*v/math.pi
for i,nm in enumerate(["Jupiter","Saturn","Uranus","Neptune"]):
    mu=1+m[i]+sum(m[j]*ring(a[i],a[j]) for j in range(4) if j!=i)
    print(f"{nm:8s} ring5 {(K0/mu-1)*1e6:+9.2f}  2body {(K0/(1+m[i])-1)*1e6:+9.2f}")
