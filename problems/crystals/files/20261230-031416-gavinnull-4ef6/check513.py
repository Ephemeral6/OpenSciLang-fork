"""Second, independent rigorous check of a dual certificate, using the integer-interval / DFT / Bernstein
routines of UknownPerson's verify513.py (lj-r36-fft-check) unchanged.  verify513.py itself is hard-wired to
the five certificates of 13c8 by SHA-256; this wrapper only bypasses that manifest, i.e. it calls the same
decode(), objective(), spectrum() and projection() functions on a new file.

usage: python check513.py path/to/verify513.py cert.json gap
  gap: proved lower threshold for F on [0, inf), e.g. 0.0000009 (must be < the margin used by make_cert.py)
Prints the exact ceiling -lam A6^2/(2 A12) and the derived ceiling with lam replaced by lam/(1-gap).
"""
import importlib.util, sys, time
from fractions import Fraction as Q

spec = importlib.util.spec_from_file_location('verify513', sys.argv[1])
v513 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v513)
raw = open(sys.argv[2], 'rb').read().replace(b'\r\n', b'\n')
gap = Q(sys.argv[3])
import json
R = Q(json.loads(raw)['R']); assert R.denominator == 1
t0 = time.time()
v = v513.decode(raw, int(R))
print(f'R={v.R} shells={len(v.shells)} ramps={len(v.ramps)} lam={v.lam} F0={v513.fmt(v.origin())}')
raw_obj, opt = v513.objective(v)
v513.need(v.origin() > gap, 'zero frequency')
v513.spectrum(v, gap)
v513.projection(v)
print('  derived scaled ceiling if lambda is divided by (1-gap):', v513.fmt(opt/(1 - gap), 12, True))
print(f'  PASS R={v.R} seconds={time.time()-t0:.1f}')
