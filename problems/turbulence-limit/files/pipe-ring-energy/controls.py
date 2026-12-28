"""Counterexamples and independent checks for ring-energy prediction."""
from pathlib import Path
import sys
import numpy as np

from energy import N, RE, LENGTHS, load, save, read, extract, cyclic, energy


def controls():
    n = 128
    x = 2*np.pi*np.arange(n)/n
    a = np.arange(1,n//2+1)
    W = np.array([(a>=10).astype(float), a**4/(a**4+20.**4)])
    records = []
    for eta in (-.5,0.,.5):
        # Low wave cos(2x) is removed by the first filter. Each high carrier
        # has energy (1+eta cos(2x))^2 about the ring at low harmonics.
        u = 5+np.cos(2*x)+np.sqrt(2)*(1+eta*np.cos(2*x))*np.cos(25*x)
        vel,q,f,h = extract(u,W,4)
        assert abs(vel[1]-.5)<1e-12
        expected = np.array([0.,eta,0.,eta**2/4])
        assert max(abs(q[0]-expected)) < 1e-12
        assert abs(h[0]-1-eta**2/2)<1e-12
        # Even with a smooth filter the known k=2 coefficient only depends on
        # the 23/25 and 25/27 pairs.
        pred = eta/2*np.sqrt(W[1,24])*(np.sqrt(W[1,22])+np.sqrt(W[1,26]))
        assert abs(q[1,1]-pred)<1e-12
        records.append(dict(test="AM",a=eta,expected=pred,observed=q[1,1].real))
    # Nyquist sidebands wrap around a sampled grid. The low beat from a
    # single wave at n/2-1 is at index two and has coefficient 1/4.
    u = np.cos((n//2-1)*x)
    q = extract(u,W,4)[1]
    assert abs(q[0,1]-.25)<1e-12
    records.append(dict(test="alias",a=n//2-1,expected=.25,observed=q[0,1].real))
    rng = np.random.default_rng(13)
    q,z = [rng.normal(size=(6,4))+1j*rng.normal(size=(6,4)) for _ in range(2)]
    direct = [energy(q-z*np.exp(1j*s*np.arange(1,5)))/energy(q) for s in x]
    trial = cyclic(q,z,n)
    assert abs(min(direct)-trial["best_shift_error"])<1e-12
    assert sum(v<=direct[0]+1e-12 for v in direct)==trial["shift_count"]
    return records


def main(plane,dns,out):
    results = controls()
    y,w,a,p = load(plane,dns)
    rows = []
    for r in read(out/"modes.csv"):
        i = int(r["ring"])-1
        m = int(r["mode"])
        if m==1 and float(r["L"])==LENGTHS[0]:
            # Full complex DFT. No use of the filtered field in physical space.
            u = np.fft.fft(a[i])/N
            u[0] = 0.
            n = np.rint(np.fft.fftfreq(N)*N).astype(int)
            a0, a1 = y[:2]
            g = (a1*a[0]/a0-a0*a[1]/a1)/(a1-a0)
        if m == 1:
            s = abs(n)*float(r["L"])/(2*np.pi*RE)
            band = u*s**2/np.sqrt(1+s**4)
        v = np.roll(band[::-1],m+1)
        q = np.dot(band,v)
        first = complex(float(r["q_re"]),float(r["q_im"]))
        # Unwrapped terms exclude k1 + k2 = m +/- N. Keep the signed
        # convention -N/2 at Nyquist and report the size of discarded terms.
        opposite = np.roll(n[::-1],m+1)
        alias = n+opposite != m
        out_of_range = abs(np.dot(band[alias],v[alias]))
        theta = np.arange(N)*2*np.pi/N
        h = np.mean(g*np.exp(-1j*m*theta))
        h0 = complex(float(r["T_re"]),float(r["T_im"]))
        assert abs(h-h0)<1e-12 and abs(q-first)<1e-11
        rows.append(dict(ring=i+1,L=r["L"],k=m,q_gap=abs(q-first),stress_gap=abs(h-h0),
                         alias_amplitude=out_of_range))
    save(out/"controls.csv",results)
    save(out/"direct.csv",rows)
    print("maximum discrepancies", max(x["q_gap"] for x in rows),max(x["stress_gap"] for x in rows),
          "largest alias amplitude",max(x["alias_amplitude"] for x in rows))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
