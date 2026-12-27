#!/usr/bin/env python3
"""Gaussian (quasi-normal) prediction of the low-wavenumber spectrum of
Q = u'^2 on one Rome pipe-DNS wall-parallel shell snapshot.

Usage: python -I gauss_split.py SRC DTYPE OUT.npz [work]
  SRC   path to .q.gz shell file, or '-' = gzip stream on stdin
  DTYPE f4 / f8 (little endian, per database README)
  work  optional working precision f8 (default) or f4 (used for G to fit memory)

Normalised DFT: uhat_q = (1/N) sum_j u'_j exp(-i q.j), N = Nz*Ntheta,
P_q = |uhat_q|^2 (sum_q P_q = variance).
  measured  M(k)  = |Qhat_k|^2,  Q = u'^2 - mean(u'^2)
  Gaussian  G(k)  = 2 sum_q P_q P_{k-q}   (k != 0)
            G0    = sum_q P_q^2           (unbiased for Var(Qbar) if Gaussian)
computed via the circular autocovariance C(r) = (1/N) sum_j u_j u_{j+r}:
  sum_q P_q P_{k-q} = (1/N) sum_r C(r)^2 exp(-i k.r).
Stores the low-k block n = 0..NT (theta), m = -MZ..MZ (axial) of M and G, and the
complex low-k coefficients of uhat and Qhat (for a linear-modulation fit).
No field data are stored.
"""
import gzip, hashlib, struct, sys
import numpy as np

NT, MZ = 16, 32


def read_shell(src, dt, work=np.float64):
    dtype = np.dtype('<' + dt)
    sha = hashlib.sha256()

    class H:
        def __init__(self, f):
            self.f = f

        def read(self, n=-1):
            b = self.f.read(n)
            sha.update(b)
            return b

    raw = sys.stdin.buffer if src == '-' else open(src, 'rb')
    gz = gzip.GzipFile(fileobj=H(raw), mode='rb')

    def exact(n):
        parts, got = [], 0
        while got < n:
            c = gz.read(n - got)
            if not c:
                raise EOFError
            parts.append(c)
            got += len(c)
        return b''.join(parts)

    m1 = struct.unpack('<i', exact(4))[0]
    dims = struct.unpack('<4i', exact(16))
    m2 = struct.unpack('<i', exact(4))[0]
    assert m1 == m2 == 16, (m1, m2)
    nt1, _, nz, _ = dims
    U = np.empty((nz, nt1 - 1), dtype=work)
    row = nt1 * dtype.itemsize
    k, pend, nrec, dup = 0, b'', 0, 0.0
    while True:
        head = struct.unpack('<i', exact(4))[0]
        nrec += 1
        left = abs(head)
        while left:
            c = gz.read(min(left, 1 << 25))
            if not c:
                raise EOFError
            left -= len(c)
            pend += c
            n = len(pend) // row
            if n:
                u = np.frombuffer(pend[:n * row], dtype=dtype).reshape(n, nt1)
                pend = pend[n * row:]
                dup = max(dup, float(np.abs(u[:, -1] - u[:, 0]).max()))
                U[k:k + n] = u[:, :-1]
                k += n
        tail = struct.unpack('<i', exact(4))[0]
        assert abs(tail) == abs(head)
        if head > 0:
            break
    assert k == nz and not pend
    gz.read()
    while raw.read(1 << 20):
        pass
    return U, dict(dims=dims, nrec=nrec, dup=dup, sha=sha.hexdigest())


def low_block(F):
    """F: rfft2 output, axes (z, theta). Return block [m=-MZ..MZ, n=0..NT]."""
    idx = np.r_[np.arange(-MZ, 0), np.arange(0, MZ + 1)]
    return F[idx][:, :NT + 1]


def analyse(U):
    nz, nt = U.shape
    N = nz * nt
    Ubar = float(U.mean(dtype=np.float64))
    u = U - U.dtype.type(Ubar)
    var = float((u.astype(np.float64) ** 2).mean()) if u.dtype != np.float64 else float((u * u).mean())
    A = np.fft.rfft2(u)
    Ublk = low_block(A).astype(np.complex128) / N   # low-k uhat (complex), for modulation fit
    Pq = (A.real ** 2 + A.imag ** 2)          # = N^2 P_q
    del A
    C = np.fft.irfft2(Pq, s=(nz, nt)) / N      # circular autocovariance
    # sum_q P_q^2 with Hermitian weights (rfft half-plane)
    w = np.full(Pq.shape[1], 2.0)
    w[0] = 1.0
    if nt % 2 == 0:
        w[-1] = 1.0
    # azimuthal 1-D spectrum of u' (sum over axial modes), n = 0..nt/2, and its m = 0 part
    Eth = Pq.sum(axis=0, dtype=np.float64) * w / N ** 2
    Eth_m0 = Pq[0].astype(np.float64) * w / N ** 2
    P2 = Pq ** 2 * w
    G0_direct = float(P2.sum(dtype=np.float64)) / N ** 4
    P4 = float((Pq.astype(np.float64) ** 4 * w).sum()) / N ** 8
    # ten modes contributing most to sum P^2 (m = signed axial index, n = theta index)
    flat = np.argpartition(P2.ravel(), -10)[-10:]
    flat = flat[np.argsort(-P2.ravel()[flat])]
    mi, ni = np.unravel_index(flat, P2.shape)
    top = np.stack([np.where(mi > nz // 2, mi - nz, mi), ni, P2.ravel()[flat] / N ** 4 / G0_direct], 1)
    del Pq, P2
    B = np.fft.rfft2(C * C) / N                # sum_q P_q P_{k-q}
    del C
    Gblk = 2.0 * low_block(B).real
    G0 = float(B[0, 0].real)
    del B
    Q = u * u
    Q -= Q.mean()
    del u
    Qh = np.fft.rfft2(Q) / N
    del Q
    Qblk = low_block(Qh).astype(np.complex128)
    Mblk = np.abs(Qblk) ** 2
    return dict(nz=nz, nt=nt, Ubar=Ubar, var=var, G0=G0, G0_direct=G0_direct, P4=P4, top=top,
                Gblk=Gblk, Mblk=Mblk, Ublk=Ublk, Qblk=Qblk, Eth=Eth, Eth_m0=Eth_m0)


if __name__ == '__main__':
    src, dt, out = sys.argv[1], sys.argv[2], sys.argv[3]
    work = np.float32 if len(sys.argv) > 4 and sys.argv[4] == 'f4' else np.float64
    U, info = read_shell(src, dt, work)
    print('dims', info['dims'], 'subrecords', info['nrec'], 'dup', info['dup'], flush=True)
    r = analyse(U)
    del U
    print('Ubar %.6f var %.6f G0 %.6e G0_direct %.6e' % (r['Ubar'], r['var'], r['G0'], r['G0_direct']))
    print('sha256', info['sha'])
    np.savez(out, sha=info['sha'], NT=NT, MZ=MZ, **r)
