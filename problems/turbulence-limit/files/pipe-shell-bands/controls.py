"""Exact small-grid examples, a shared-phase counterexample and direct shift checks."""
from pathlib import Path
import sys
from itertools import product
import numpy as np

from bands import coefficients, save
from split import theory, grouping, alignment, power, holm


def main(out):
    checks = []
    N, K = 32, 4
    x, t = 2*np.pi*np.indices((N,N))/N
    for eta in (-.75,0.,.75):
        # The axial average is cos(x), the residual variance is (1+eta cos(x))^2.
        u = np.cos(x)+np.sqrt(2)*(1+eta*np.cos(x))*np.cos(3*t)
        d, v, q, direct = coefficients(np.split(u,4),0.,N,8,K)
        goal = np.array([eta,(1+eta**2)/4,0.,0.])
        assert np.max(abs(q-goal)) < 1e-13
        assert np.max(abs(d[0,1:]-[0.,.25,0.,0.])) < 1e-13
        assert np.max(abs(d[3,1:]-[eta,eta**2/4,0.,0.])) < 1e-13
        val, pos, both, curve = alignment(v,direct,N)
        assert abs(val-eta/2) < 1e-13
        assert np.max(abs(curve-eta/2*np.cos(x[:,0]))) < 1e-13
        if eta != 0:
            assert (pos,both) == ((1,2) if eta > 0 else (N,2))
        checks.append(dict(test="modulated", parameter=eta, observed=val, target=eta/2,
                           variance=curve.var(), expected_variance=eta**2/8))
    # An isolated Nyquist component has no partner; its square has factor one.
    u = (1+.5*np.cos(x))*(-1.)**np.indices((N,N))[1]
    d, v, q, direct = coefficients(np.split(u,4),0.,N,8,K)
    assert abs(d[-1,1]-.5) < 1e-13 and abs(q[0]-.5) < 1e-13
    # Compare shifting an entire complex transverse pair in real space with
    # shifting its resolved energy vector, with a second mode left fixed.
    u = np.cos(x)+np.cos(3*t+x)+np.sin(2*t)*(1+.3*np.sin(2*x))
    d, _, _, _ = coefficients(np.split(u,4),0.,N,8,K)
    for shift in range(N):
        z = np.fft.rfft(u,axis=1)
        z[:,2] = np.roll(z[:,2],shift)
        a = np.fft.irfft(z, n=N, axis=1)
        p = np.fft.rfft(np.mean(a*a,axis=1),norm="forward")
        q = d.sum(axis=0)+d[2]*(np.exp(-2j*np.pi*shift*np.arange(K+1)/N)-1)
        assert max(abs(p[:K+1]-q)) < 1e-13
        assert np.max(abs(abs(np.fft.fft2(u))-abs(np.fft.fft2(a)))) < 1e-10
    # Exact orbit, all independent relative shifts. One shift per group, not per k.
    for n in (9, 12, 19):
        rng = np.random.default_rng(n)
        z = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        orbit = np.array([(0,)+p for p in product(range(n),repeat=3)])
        values = np.sum(abs(np.sum(z[None,:,:]*np.exp(
            2j*np.pi*orbit[:,:,None]*np.arange(1,5)/n),axis=1))**2,axis=1)
        m, v = theory(z)
        assert abs(values.mean()-m) < 1e-11 and abs(values.var()-v) < 1e-10
        checks.append(dict(test="orbit", parameter=n, observed=values.mean(), target=m,
                           variance=values.var(), expected_variance=v))
    # Keeping two large opposing coefficients together preserves suppression.
    z = np.array([[0.],[1.],[3.],[-3.]],complex)
    a, _ = theory(grouping(z,"individual"))
    b, _ = theory(grouping(z,"dyadic"))
    assert a == 19 and b == 1 and power(z.sum(axis=0)) == 1
    # At exactly Nyquist the stated variance formula would fail.
    values = (1+(-1.)**np.arange(8))**2
    m,v = theory(np.ones((2,1)))
    assert values.var() == 4 and v == 2
    checks.append(dict(test="excluded_nyquist",parameter=8,observed=values.mean(),target=m,
                       variance=values.var(),expected_variance=v))
    assert np.allclose(holm([.1,.04,.01]), [.1,.08,.03])
    save(out/"controls.csv",checks)
    print("passed all controls")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
