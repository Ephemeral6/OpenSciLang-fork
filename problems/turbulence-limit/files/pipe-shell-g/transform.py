"""Full-grid circular convolution with a temporary tiled array on disk."""
from pathlib import Path
from tempfile import TemporaryFile
import sys

import numpy as np
from numpy.fft import rfft, irfft, fft, ifft

from fetch import ORDER, SIZES
from shell import shell, save


class Strips:
    def __init__(self, f, n, b):
        assert n % (2*b) == 0
        self.f, self.n, self.b = f, n, b
        self.ni, self.nj = n//b, n//(2*b)+1

    def seek(self, i, j):
        self.f.seek(((i*self.nj)+j)*self.b*self.b*16)

    def put_row(self, i, a):
        buf = np.zeros((self.nj, self.b, self.b), dtype=np.complex128)
        buf[:-1] = a[:, :-1].reshape(self.b, self.nj-1, self.b).transpose(1, 0, 2)
        buf[-1, :, 0] = a[:, -1]
        self.seek(i, 0)
        self.f.write(memoryview(buf).cast("B"))

    def get_row(self, i):
        self.seek(i, 0)
        v = np.empty((self.nj, self.b, self.b), dtype=np.complex128)
        assert self.f.readinto(v) == v.nbytes
        return v.transpose(1, 0, 2).reshape(self.b, -1)[:, :self.n//2+1]

    def get_col(self, j):
        buf = np.empty((self.ni, self.b, self.b), dtype=np.complex128)
        for i in range(self.ni):
            self.seek(i, j)
            assert self.f.readinto(buf[i]) == buf[i].nbytes
        return buf.reshape(self.n, self.b)[:, :1 if j == self.nj-1 else self.b]

    def put_col(self, j, a):
        for i in range(self.ni):
            self.seek(i, j)
            t = np.ascontiguousarray(a[i*self.b:(i+1)*self.b, :])
            if j == self.nj-1:
                t = np.pad(t, ((0, 0), (0, self.b-1)))
            self.f.write(memoryview(t).cast("B"))


def top_modes(p, first, n, count=14):
    # One member of each conjugate pair. Exclude negative axial frequencies
    # only in the two self-conjugate azimuthal columns.
    a = p.copy()
    for col in (0, n//2):
        if first <= col < first+p.shape[1]:
            a[n//2+1:, col-first] = -1.
    best = np.argpartition(a.ravel(), -count)[-count:]
    modes = []
    for k in best:
        m, i = divmod(int(k), a.shape[1])
        if m > n//2:
            m -= n
        if a[m, i] > 0:
            modes.append((a[m, i], m, i+first))
    return modes


def reduce_field(stream, n, b, folder, lim=16):
    # Axial mode m is signed. Only n_theta >= 0 need be retained.
    iq = np.arange(-lim, lim+1)
    retain = lim+1
    low = np.empty((n, retain), complex)
    qlow = np.empty_like(low)
    glow = np.empty_like(low)
    ms = 0.
    count = 0
    with TemporaryFile(dir=folder) as f:
        stage = Strips(f, n, b)
        for i, v in enumerate(stream):
            assert v.shape == (b, n)
            sl = slice(i*b, (i+1)*b)
            a = rfft(v, axis=1, norm="forward")
            stage.put_row(i, a)
            low[sl] = a[:, :retain]
            qlow[sl] = rfft(v*v, axis=1, norm="forward")[:, :retain]
            ms += float(np.mean(v*v))*b/n
            count += b
        assert count == n
        mean = float(np.mean(low[:, 0].real))
        us = fft(low, axis=0, norm="forward")[iq]
        qs = fft(qlow, axis=0, norm="forward")[iq]-2*mean*us
        us[lim, 0] = 0.
        qs[lim, 0] += mean**2
        # P is computed strip by strip, fully resolved, including Nyquist.
        sums = np.zeros(3)
        real_terms = np.zeros(3)
        direct = np.zeros(4)
        leaders, spectrum = [], []
        # Retain the few P values needed to evaluate 2q=k on the torus.
        diagonal = {}
        for j in range(stage.nj):
            lo = j*b
            part = stage.get_col(j)
            p = np.abs(fft(part, axis=0, norm="forward"))**2
            if j == 0:
                p[0, 0] = 0.
            ix = np.arange(lo, lo+p.shape[1])
            w = np.where((ix == 0) | (ix == n//2), 1., 2.)
            axes = p[::n//2, :][:, w == 1]
            for r, power in enumerate((1, 2, 4)):
                sums[r] += np.sum(p**power*w)
                real_terms[r] += np.sum(axes**power)
            leaders.extend(top_modes(p, lo, n))
            spectrum.extend((np.sum(p, axis=0)*w).tolist())
            for m in range(1, 5):
                direct[m-1] += 2*np.sum(p*np.roll(p, m, axis=0)*w)
            for t in ix:
                if min(t, n//2-t) <= lim//2:
                    for i in range(-lim//2, lim//2+1):
                        for shift in (0, n//2):
                            diagonal[((i+shift) % n, t)] = p[(i+shift) % n, t-lo]
            stage.put_col(j, ifft(p, axis=0, norm="forward"))
        leaders = sorted(leaders, reverse=True)[:12]
        for i in range(stage.ni):
            mat = stage.get_row(i)
            c = irfft(mat, n=n, norm="forward", axis=1)
            glow[i*b:(i+1)*b] = rfft(2*c*c, axis=1, norm="forward")[:, :retain]
        gg = fft(glow, axis=0, norm="forward")[iq]
    assert np.max(abs(gg.imag)) < 3e-12
    g = gg.real
    assert abs(g[lim, 0]-2*sums[1]) < 2e-11
    assert abs(sums[0]-qs[lim, 0].real) < 2e-10
    assert abs(ms-mean**2-sums[0]) < 2e-10
    dmax = max(abs(g[lim+1:lim+5, 0]-direct))
    assert dmax < 2e-12
    fixed = g.copy()
    for m in iq:
        for t in range(retain):
            if m % 2 == t % 2 == 0 and (m or t):
                for h in (m//2, m//2+n//2):
                    i, j = h % n, t//2
                    fixed[m+lim, t] -= diagonal[i, j]**2
                    fixed[m+lim, t] -= diagonal[(-i) % n, n//2-j]**2
    fixed[lim, 0] = 0.
    return us, qs, g, fixed, sums, real_terms, mean, leaders, spectrum, dmax


def process(case, source, out, work, b=128):
    i = ORDER.index(case)
    n = SIZES[i]
    checks = {}
    ans = reduce_field(shell(source, case, b, checks), n, b, work)
    u, q, g, phase, sums, real, mean, leaders, spectrum, gap = ans
    checks.update(mean=mean, variance=sums[0], sumP2=sums[1], sumP4=sums[2],
                  selfP=real[0], selfP2=real[1], selfP4=real[2], direct_gap=gap)
    save(out/(case+"_run.csv"), [checks])
    save(out/(case+"_leaders.csv"), [dict(case=case, power=p, m_z=m, n_theta=t,
            share_G0=(1 if m % (n//2) == t % (n//2) == 0 else 2)*p*p/sums[1])
            for p, m, t in leaders])
    save(out/(case+"_modes.csv"), [dict(case=case, m_z=m, n_theta=t, u_real=u[m+16,t].real,
            u_imag=u[m+16,t].imag, q_real=q[m+16,t].real, q_imag=q[m+16,t].imag,
            M=abs(q[m+16,t])**2, G=g[m+16,t], phase=phase[m+16,t])
            for m in range(-16, 17) for t in range(17) if t or m > 0])
    save(out/(case+"_theta.csv"), [dict(case=case, mode=i, energy=p)
            for i, p in enumerate(spectrum[:33])])
    print(case, mean, sums, gap, leaders[:2], flush=True)


if __name__ == "__main__":
    source, out, work = map(Path, sys.argv[1:4])
    for p in (out, work):
        p.mkdir(parents=True, exist_ok=True)
    for case in (sys.argv[4] if len(sys.argv) > 4 else ORDER):
        process(case, source, out, work)
