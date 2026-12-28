"""Second resolution check on the C data and grid variants in Fig. 11(c)."""
import hashlib
from pathlib import Path
import re
import sys

import numpy as np
from pypdf import PdfReader

from digitize import PRE, JOURNAL


def read(pre, final, scratch):
    for src, digest in [(pre, PRE), (final, JOURNAL)]:
        assert hashlib.sha256(src.read_bytes()).hexdigest() == digest
    f = PdfReader(pre).pages[15]["/Resources"]["/XObject"]["/Im49"].get_object()
    old = f.get_data().decode("latin1")
    axes, body = old.split("0.340088 0.710938 0.910156 RG")
    xt = np.array(re.findall(r"([0-9.]+) 329 m\n\1 (?:344\.5|360\.5) l", axes), float)
    yt = np.array(re.findall(r"381\.5 ([0-9.]+) m\n413 \1 l", axes), float)
    assert (len(xt), len(yt)) == (28, 5)
    curves = re.findall(r"[-.0-9]+ [-.0-9]+ m\n(?:[-.0-9]+ [-.0-9]+ l\n)+", body)
    line = [np.array(re.findall(r"([-.0-9]+) ([-.0-9]+) [ml]", q), float)
            for q in curves[:5]]
    assert [len(r) for r in line] == [158, 250, 69, 158, 158]
    assert np.array_equal(line[1][-1], line[2][0])
    lines = [line[0], np.vstack([line[1], line[2][1:]]), line[3], line[4]]
    journal = PdfReader(final).pages[17].get_contents().get_data().decode("latin1")
    j = journal.rsplit(".34118 .7098 .9098 RG", 1)[1].split("0 0 0 RG")[0]
    chunks = re.findall(r"q 1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm 0 0 m\n"
                        r"((?:[-.0-9]+ [-.0-9]+ l\n)+)S", j)
    assert len(chunks) == 12
    error = []
    for seq, (x, y, paths) in zip(lines, chunks[:4]):
        z = np.array(re.findall(r"([-.0-9]+) ([-.0-9]+) l", paths), float)
        page = np.vstack([[0., 0.], z])+[float(x), float(y)]
        scaled = (page-[178.186, 252.607])*[2214.5/176.752, 1328.5/106.036]+[381.5, 329.]
        assert np.all(np.diff(seq[:, 0]) > 0)
        idx = np.searchsorted(seq[:, 0], np.rint(2*scaled[:, 0])/2)
        assert np.all(np.diff(idx) > 0)
        error.append(np.max(abs(scaled-seq[idx])))
        assert np.array_equal(np.rint(2*scaled)/2, seq[idx])
        omitted = sorted(set(range(len(seq)))-set(idx))
        if omitted:
            print("missing indices (zero-based)", omitted)
            for u in omitted:
                j0, j1 = max(idx[idx < u]), min(idx[idx > u])
                a, b = seq[u]-seq[j0], seq[j1]-seq[j0]
                print("collinearity", seq[u], a[0]*b[1]-a[1]*b[0])
                assert a[0]*b[1] == a[1]*b[0]
    print("maximum change of line vertex after frame alignment", error)
    np.savez(scratch/"eleven.npz", xt=xt, yt=yt, journal_error=error,
             **dict(zip(("C", "C-FY", "C-L", "C-LL"), lines)))


if __name__ == "__main__":
    read(*map(Path, sys.argv[1:]))
