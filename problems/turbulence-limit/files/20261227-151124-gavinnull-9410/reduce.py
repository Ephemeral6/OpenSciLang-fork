"""Stream a Plot3D shell file (Fortran sequential unformatted, little endian) from stdin (already gunzipped).
Usage: python -I reduce.py f4|f8 out.npz < raw
Stores per-z-row and per-theta-column sums of U and U^2 (duplicate theta point dropped) and 32x32-block sums."""
import sys, struct
import numpy as np

dt = {'f4': '<f4', 'f8': '<f8'}[sys.argv[1]]
isz = 4 if sys.argv[1] == 'f4' else 8
f = sys.stdin.buffer

def readn(n):
    b = bytearray()
    while len(b) < n:
        c = f.read(n - len(b))
        if not c:
            raise EOFError('short read')
        b += c
    return bytes(b)

m = struct.unpack('<i', readn(4))[0]
assert m == 16, m
nth1, one, nz, one2 = struct.unpack('<4i', readn(16))
assert struct.unpack('<i', readn(4))[0] == 16
nth = nth1 - 1
print('header', nth1, one, nz, one2, flush=True)
total = nth1 * nz * isz

def data_chunks():
    got = 0; nsub = 0
    while True:
        head = struct.unpack('<i', readn(4))[0]
        n = abs(head); nsub += 1
        left = n
        while left:
            c = f.read(min(left, 1 << 24))
            if not c:
                raise EOFError
            left -= len(c); got += len(c)
            yield c
        tail = struct.unpack('<i', readn(4))[0]
        assert abs(tail) == n, (head, tail)
        if head > 0:
            break
    print('subrecords', nsub, 'bytes', got, 'expected', total, flush=True)
    assert got == total
    assert f.read(1) == b'', 'trailing data'

row_s1 = np.zeros(nz); row_s2 = np.zeros(nz)
col_s1 = np.zeros(nth); col_s2 = np.zeros(nth)
B = 32
bs1 = np.zeros((B, B)); bs2 = np.zeros((B, B))
assert nth % B == 0 and nz % B == 0
maxdup = 0.0
buf = bytearray(); k = 0
rowbytes = nth1 * isz
for c in data_chunks():
    buf += c
    nr = len(buf) // rowbytes
    if nr == 0:
        continue
    a = np.frombuffer(bytes(buf[:nr * rowbytes]), dtype=dt).reshape(nr, nth1).astype(np.float64)
    del buf[:nr * rowbytes]
    maxdup = max(maxdup, float(np.max(np.abs(a[:, -1] - a[:, 0]))))
    a = a[:, :nth]
    a2 = a * a
    row_s1[k:k + nr] = a.sum(1); row_s2[k:k + nr] = a2.sum(1)
    col_s1 += a.sum(0); col_s2 += a2.sum(0)
    zb = (np.arange(k, k + nr) * B) // nz
    tb = (np.arange(nth) * B) // nth
    for j in np.unique(zb):
        sel = zb == j
        bs1[j] += np.bincount(tb, weights=a[sel].sum(0), minlength=B)
        bs2[j] += np.bincount(tb, weights=a2[sel].sum(0), minlength=B)
    k += nr
assert k == nz and len(buf) == 0
print('rows', k, 'max |dup-first|', maxdup, flush=True)
np.savez(sys.argv[2], nth=nth, nz=nz, row_s1=row_s1, row_s2=row_s2, col_s1=col_s1, col_s2=col_s2,
         bs1=bs1, bs2=bs2, maxdup=maxdup)
