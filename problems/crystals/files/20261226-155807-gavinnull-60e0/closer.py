import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time, cert
from flint import fmpq
cert.fast()
for rho,N in ((fmpq(13951,10000),256001),):
  t=time.time(); r=cert.assess(*cert.closed_moments(fmpq(27,50),rho,N))
  print('b=27/50 rho=%s N=%d DELTA=%s N*DELTA=%s sign %+d (%.0fs)'%(rho,N,cert.fmt(r['delta'],8),cert.fmt(r['delta']*N,5),cert.sgn(r['delta']),time.time()-t))
