"""Positive control: write a small Plot3D shell file with known values, split record 2 into 2 gfortran
sub-records; print true row/col sums for comparison with reduce.py output. Usage: python -I synth.py out.raw f4|f8"""
import sys, struct
import numpy as np
nth, nz = 64, 96
dt = '<f4' if sys.argv[2] == 'f4' else '<f8'
rng = np.random.default_rng(7)
a = (8 + 2.7 * rng.standard_normal((nz, nth))).astype(dt)
full = np.concatenate([a, a[:, :1]], 1)
data = full.tobytes()
cut = len(data) // 3
with open(sys.argv[1], 'wb') as f:
    f.write(struct.pack('<i', 16) + struct.pack('<4i', nth + 1, 1, nz, 1) + struct.pack('<i', 16))
    p1, p2 = data[:cut], data[cut:]
    f.write(struct.pack('<i', -len(p1)) + p1 + struct.pack('<i', len(p1)))
    f.write(struct.pack('<i', len(p2)) + p2 + struct.pack('<i', -len(p2)))
x = a.astype(np.float64)
np.save(sys.argv[1] + '.truth.npy', x)
print('true mean', x.mean(), 'var', x.var())
