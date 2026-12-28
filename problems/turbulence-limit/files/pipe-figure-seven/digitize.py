"""Read Figure 7 marker centers from Pirozzoli's preprint and journal PDFs.
The coordinate arrays remain in scratch. Only comparison metrics are exported.
"""
import csv
import hashlib
from pathlib import Path
import re
import sys

import numpy as np
from pypdf import PdfReader

PRE = "81bfc9084c005f89f913a2148de989e6d7a7748e09ee8ad82818c4c2fbe874a4"
JOURNAL = "7c4a23dc66b0dcb93d0df642cc4c2dee8c7999e820564a007ea783d63c81b97d"
CASES = "BCDEFG"


def extract(pre, final, scratch, out):
    for file, expected in [(pre, PRE), (final, JOURNAL)]:
        assert hashlib.sha256(file.read_bytes()).hexdigest() == expected
    form = PdfReader(pre).pages[10]["/Resources"]["/XObject"]["/Im39"].get_object()
    a = form.get_data().decode("latin1")
    b = PdfReader(final).pages[11].get_contents().get_data().decode("latin1")
    # The arXiv form draws both a zero-length stroke with a round cap and
    # a 4-cubic circle. Recompute centers from opposite cubic endpoints too.
    color = r"(?m)^([0-9.]+ [0-9.]+ [0-9.]+) RG$"
    cut = list(re.finditer(color, a))
    assert len(cut) == 18
    # Axis ticks. Retain both logarithmic decades and intermediate ticks.
    ticks = a[cut[0].end():cut[1].start()]
    yt = np.array(re.findall(r"402\.5 ([0-9.]+) m\n434 \1 l", ticks), float)
    xt = np.array(re.findall(r"([0-9.]+) 329 m\n\1 (?:344\.5|360\.5) l", ticks), float)
    assert len(yt) == 8 and len(xt) == 37
    assert "402.5 1657.5 m\n402.5 329 l\n2617 329 l" in a
    assert "161.337 634.809 cm 0 0 m\n207.479 0 -207.479 -124.468 re" in b
    jgroups = re.split(r"(?<!\S)[.0-9]+ [.0-9]+ [.0-9]+ RG", b)
    results = []
    arrays = dict(yt=yt, xt=xt)
    for idx, tag in enumerate(CASES, 1):
        content = a[cut[idx].end():cut[idx+1].start()]
        pts = np.array(re.findall(r"1 J\n([0-9.]+) ([0-9.]+) m\n\1 \2 l\nS", content), float)
        ends = np.array(re.findall(r"([0-9.]+) ([0-9.]+) c\n", content), float)
        mid = ends.reshape(len(pts), 4, 2).mean(axis=1)
        assert np.max(abs(mid-pts)) < .004
        assert np.all(2*pts == np.rint(2*pts)) and np.all(np.diff(pts[:, 0]) >= 0)
        j = jgroups[idx+1]
        # Publisher coordinates are absolute translations in page space.
        q = np.array(re.findall(r"1 J\s+q 1 0 0 1 ([\d.]+) ([\d.]+) cm 0 0 m\s+0 0 l", j), float)
        assert q.shape == pts.shape
        normalized = (q-[161.337, 510.341])*[2214.5/207.479, 1328.5/124.468]+[402.5, 329.]
        delta = abs(normalized-pts)
        assert np.max(delta) < .025
        assert np.array_equal(np.rint(2*normalized)/2, pts)
        results.append(dict(case=tag, circles=len(pts), cubic_check=np.max(abs(mid-pts)),
                            journal_dx=np.max(delta[:, 0]), journal_dy=np.max(delta[:, 1]),
                            repeated_x=np.sum(np.diff(pts[:, 0]) == 0)))
        arrays[tag] = pts
    scratch.mkdir(exist_ok=True, parents=True)
    out.mkdir(exist_ok=True, parents=True)
    np.savez(scratch/"markers.npz", **arrays)
    with (out/"editions.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, list(results[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(results)
    print(xt, yt)
    print(sum(v["circles"] for v in results), "matching symbols")


if __name__ == "__main__":
    extract(*map(Path, sys.argv[1:]))
