"""Repeat with swapped axes and a different tile size, checking all published modes."""
import csv
from pathlib import Path
import sys
from tempfile import TemporaryFile
import numpy as np

from fetch import ORDER, SIZES
from shell import shell, save
from transform import reduce_field


def swap_stream(stream, n, b, work):
    # Write each azimuth-by-z tile as a contiguous block and read in the other order.
    with TemporaryFile(dir=work) as f:
        count = n//b
        for v in stream:
            buf = np.ascontiguousarray(v.T.reshape(count, b, b))
            f.write(memoryview(buf).cast("B"))
        assert f.tell() == 8*n*n
        for i in range(count):
            a = np.empty((count, b, b), dtype="f8")
            for j in range(count):
                f.seek((j*count+i)*8*b*b)
                assert f.readinto(a[j]) == 8*b*b
            yield a.transpose(1, 0, 2).reshape(b, n)


def read(parts, case, tag):
    with (parts/(case+"_"+tag+".csv")).open() as f:
        return list(csv.DictReader(f))


def main(source, parts, work, out):
    rows = []
    for i, case in enumerate(ORDER):
        checks = {}
        n, b = SIZES[i], 64
        trans = swap_stream(shell(source, case, b, checks), n, b, work)
        u, q, g, fixed, sums, real, mean, leaders, spec, gap = reduce_field(trans, n, b, work)
        meta = read(parts, case, "run")[0]
        old = np.array([float(meta[k]) for k in ("variance", "sumP2", "sumP4")])
        e = np.abs(old-sums)
        delta = []
        for t in read(parts, case, "modes"):
            m, j = int(t["m_z"]), int(t["n_theta"])
            old = [complex(float(t[k+"_real"]), float(t[k+"_imag"])) for k in ("u", "q")]
            old += [float(t["G"]), float(t["phase"])]
            r, s = (16+j, m) if m >= 0 else (16-j, -m)
            pair = np.array([u[r,s], q[r,s], g[r,s], fixed[r,s]])
            delta.append(abs((pair if m >= 0 else pair.conj())-old))
        peaks = np.max(delta, axis=0)
        assert max(*peaks, *e, abs(mean-float(meta["mean"]))) < 1e-10
        row = dict(case=case, modes=len(delta), err_v=e[0], err_sumP2=e[1], err_sumP4=e[2],
                   err_u=peaks[0], err_q=peaks[1], err_G=peaks[2], err_phase=peaks[3])
        print(row, flush=True)
        rows.append(row)
    save(out/"reverse.csv", rows)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
