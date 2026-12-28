"""Small independent checks on file framing, transforms and random phase moments."""
from io import BytesIO
from pathlib import Path
import struct
import sys

import numpy as np

from shell import records, save
from transform import reduce_field


def packet(v, segments, size):
    n = len(v)
    frame = struct.pack("<6i", 16, n+1, 1, n, 1, 16)
    x = np.column_stack((v, v[:, 0])).astype("<f"+str(size))
    for i, part in enumerate(np.array_split(x.ravel().view(np.uint8), segments)):
        k = len(part)
        frame += struct.pack("<i", -k if i+1 < segments else k)
        frame += part.tobytes()+struct.pack("<i", -k if i else k)
    return frame


def direct(field, limit):
    # Dense complex Fourier matrix and independent finite sums, both signs retained.
    n = len(field)
    t = np.arange(n)
    D = np.exp((-2j*np.pi/n)*np.outer(t, t))/n
    c = field-field.mean()
    a, r = D @ c @ D.T, D @ (c*c) @ D.T
    p = abs(a)**2
    g = np.zeros((2*limit+1, limit+1))
    b = np.zeros_like(g)
    for m in range(-limit, limit+1):
        for j in range(limit+1):
            for i in range(n):
                for k in range(n):
                    s, l = (m-i) % n, (j-k) % n
                    term = p[i,k]*p[s,l]
                    g[m+limit,j] += 2*term
                    if m or j:
                        b[m+limit,j] += (1 if i == s and k == l else 2)*term
    return a[-limit:].tolist()+a[:limit+1].tolist(), r, g, b


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(214093)
    n, b, k = 32, 8, 4
    i, j = np.indices((n,n))
    trials = {"white": rng.normal(7., 3., (n,n)),
              "modulated": 3+2*np.cos(2*np.pi*j/n)+(1+.6*np.cos(2*np.pi*j/n))*np.sin(10*np.pi*i/n),
              "real_corner": (-1.)**i+2*(-1.)**(i+j)+3*(-1.)**j,
              "alias": np.cos(2*np.pi*(i+j)*(n//2+1)/n),
              "constant": np.ones((n,n))*5}
    verified = []
    for name, data in trials.items():
        for size, segments in [(4, 1), (8, 3)]:
            raw = packet(data, segments, size)
            v = data.astype("<f"+str(size)).astype("f8")
            record = list(records(BytesIO(raw), n, size, b, {}))
            assert np.array_equal(np.concatenate(record), v)
            a, q, g, ph, sums, real, mean, top, spec, gap = reduce_field(iter(record), n, b, out, k)
            aa, qq, gg, pp = direct(v, k)
            truth = (np.array(aa)[:, :k+1], qq[np.arange(-k,k+1), :k+1], gg, pp)
            err = [float(np.max(np.abs(x-y))) for x,y in zip((a,q,g,ph), truth)]
            assert max(err) < 1e-10, (name, err)
            if name == "real_corner":
                assert abs(sums[1]-98) < 1e-9 and abs(real[1]-98) < 1e-9
            if name == "alias":
                # A single conjugate pair, 2q = (2,2) modulo the grid.
                assert abs(g[k+2,2]-.125) < 1e-6 and abs(ph[k+2,2]-.0625) < 1e-6
            if name == "constant":
                assert np.allclose(a, 0.) and np.allclose(q, 0.)
            verified.append(dict(test=name, bytes_per_value=size, segments=segments,
                                 err_u=err[0], err_q=err[1], err_G=err[2], err_phase=err[3]))
    x = packet(trials["white"], 3, 8)
    for name, corrupted in [("length", x[:-1]), ("periodic", x[:28]+bytes(8)+x[36:]),
                            ("dimensions", x[:4]+bytes(4)+x[8:]), ("sign", x[:-4]+struct.pack("<i", 2816))]:
        try:
            list(records(BytesIO(corrupted), n, 8, b, {}))
        except ValueError as e:
            print(name, e)
        else:
            raise AssertionError(name)
    save(out/"controls.csv", verified)
    print("maximum gap", max(v[j] for v in verified for j in v if j.startswith("err_")))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
