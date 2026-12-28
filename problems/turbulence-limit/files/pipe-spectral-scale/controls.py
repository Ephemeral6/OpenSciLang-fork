"""Positive and negative controls for the proposed file consistency test."""
from pathlib import Path
import sys

import numpy as np

from compare import peak
from reduce_maps import write


def synthetic(m, alternating=False, extra=True):
    # Azimuthal harmonics with known variance. The azimuthal mean changes
    # over time. The last term lies exactly at the Nyquist mode.
    n = np.arange(m)
    angle = 2*np.pi*n/m
    dc = np.array([-1., 1., 1., -1.]) if alternating else np.zeros(4)
    a = 2*np.cos(3*angle)+np.sin(8*angle)
    b = .5*(-1.)**n if extra else 0.
    field = dc[:, None]+a+b
    transform = np.fft.rfft(field, axis=1)/m
    one_sided = (abs(transform[:, 1:])**2).mean(axis=0)
    one_sided[:-1] *= 2
    premult = np.arange(1, m//2+1)*one_sided
    nz = np.sum(premult/np.arange(1, m//2+1))
    actual = np.mean((field-np.mean(field))**2)
    expected = (2**2+1)/2 + (1/4 if extra else 0.)
    assert abs(nz-expected) < 1e-12
    assert abs(actual-nz-float(alternating)) < 1e-12
    return actual, nz, one_sided[-1]


def main(out):
    tests = []
    def add(test, resolved, total, expected):
        actual = resolved <= total+1e-12
        assert actual == expected
        tests.append(dict(test=test, resolved=resolved, total=total,
                          margin=total-resolved, compatible=int(actual)))
    for m in [64, 512]:
        all_modes, partial, ny = synthetic(m, alternating=True)
        matched, raw, _ = synthetic(m)
        add(f"positive_missing_{m}", partial, all_modes, True)
        add(f"positive_equal_{m}", raw, matched, True)
        add(f"wrong_scale_{m}", raw*1.005, matched, False)
        add(f"restored_scale_{m}", raw*1.005, matched*1.005, True)
        add(f"double_endpoint_{m}", raw+ny, matched, False)
        add(f"no_endpoint_{m}", raw-ny, matched, True)
        add(f"different_averaging_{m}", raw, synthetic(m, extra=False)[0], False)
    x = np.array([5., 7., 11., 14., 16., 22., 35., 39.])
    f = 8.-.01*(x-15.)**2
    k, y, h = peak(x, f)
    assert abs(h-8.) < 1e-13 and abs(y-15.) < 1e-12
    add("discrete_lower", f[k], h, True)
    add("impossible_summary", f[k], h-.1, False)
    # Fitted peaks need not be ordered for pointwise ordered triples.
    # Use two interior maxima and an unambiguous ordering.
    small = np.array([0., 1., .99])
    large = np.array([.99, 1., .99])
    assert np.all(small <= large)
    triple = np.array([10., 15., 20.])
    a, b = peak(triple, small)[2], peak(triple, large)[2]
    assert a > b
    add("ordered_nodes_safe", max(small), b, True)
    add("interpolated_false_alarm", a, b, False)
    write(out/"controls.csv", tests)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
