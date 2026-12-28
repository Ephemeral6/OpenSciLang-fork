"""Read Kervella, Thevenin & Lovis arXiv:1611.03495v3 Fig C.1.
Two readers independently locate the bars. Both use the printed linear scales.
The PDF is an external input and is never written to the output.
"""
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np
import pdfplumber
from pypdf import PdfReader
from pypdf.generic import ContentStream

SHA256 = "e2806f32c5afe12bd1982e4da441627a8c0ca43260f00107e5a342a3a292ea73"
# Labels in reading order on page 7. Check both limits and number of ticks.
PANELS = [
    ("a_au", 7000, 14000, 8), ("e", .1, .9, 9), ("peri_au", 0, 12000, 7),
    ("apo_au", 12000, 18000, 7), ("P_yr", 400000, 1100000, 8),
    ("inc_deg", 95, 115, 5), ("node_deg", 100, 150, 6),
    ("arg_deg", 40, 180, 8), ("Nu_label_deg", 90, 90.30, 7),
    ("E_deg", 60, 240, 10),
]
CYAN, BLUE = (0., 1., 1.), (0., 0., 1.)


def form_bars(path):
    doc = PdfReader(path)
    sub = doc.pages[6]["/Resources"]["/XObject"]["/Im7"].get_object()
    panels, box, color, points = {}, None, None, []
    for op, tag in ContentStream(sub, doc).operations:
        if tag == b"re":
            box = tuple(map(float, op))
        elif tag == b"rg":
            color = tuple(map(float, op))
        elif tag == b"m":
            points = [tuple(map(float, op))]
        elif tag == b"l":
            points.append(tuple(map(float, op)))
        elif tag == b"B" and color == CYAN and len(points) == 4:
            panels.setdefault(box, []).append(points)
    assert len(panels) == 10
    data = []
    for (x, y, w, h), points in sorted(panels.items(), key=lambda k: (-k[0][1], k[0][0])):
        v = np.asarray(points)
        v = v[v[:, 0, 0].argsort()]
        assert np.max(abs(v[:, 0, 1] - y)) < 1e-6
        assert np.array_equal(v[:, 0, 0], v[:, 3, 0])
        assert np.array_equal(v[:, 1, 0], v[:, 2, 0])
        assert np.array_equal(v[:, 2, 1], v[:, 3, 1])
        assert np.array_equal(v[:-1, 1, 0], v[1:, 0, 0])
        data.append(((v[:, :2, 0] - x) / w, (v[:, 2, 1] - v[:, 0, 1]) * 3000 / h))
    return data


def page_bars(path):
    with pdfplumber.open(path) as f:
        page = f.pages[6]
        words = page.extract_words()
        frames = [s for s in page.rects if s["top"] > 380 and 93 < s["width"] < 95
                  and 104 < s["height"] < 106]
        assert len(frames) == 10
        data = []
        for s in sorted(frames, key=lambda x: (round(x["top"]), x["x0"])):
            a, b, y = s["x0"], s["x1"], s["bottom"]
            def inside(u):
                return a < u["x0"] < b and abs(u["bottom"] - y) < 1e-4
            bars = [v for v in page.rects + page.curves
                    if inside(v) and v["non_stroking_color"] == CYAN]
            bars.sort(key=lambda v: v["x0"])
            x = np.array([[v["x0"], v["x1"]] for v in bars])
            heights = np.array([v["height"] for v in bars])
            lines = sorted((v["x0"], bool(v["dash"])) for v in page.lines
                           if inside(v) and v["stroking_color"] == BLUE)
            assert [d for _, d in lines] == [True, False, True]
            markers = np.array([p for p, _ in lines])
            # Rotated glyphs returned in descending character order.
            ticks = [float(k["text"][::-1]) for k in words
                     if a-3 < k["x0"] < b+2 and y < k["top"] < y+4]
            data.append(((x-a)/(b-a), heights * 3000 / s["height"],
                         (markers-a)/(b-a), sorted(ticks)))
        return data


def main(path, out):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA256
    out.mkdir(parents=True, exist_ok=True)
    first, second = form_bars(path), page_bars(path)
    with (out/"panels.csv").open("w", newline="") as f, (out/"bins.csv").open("w", newline="") as g:
        a, b = csv.writer(f, lineterminator="\n"), csv.writer(g, lineterminator="\n")
        a.writerow("axis bars total x_diff_fraction max_count_residual dashed_lo solid dashed_hi "
                   "q16_lo q16_hi q50_lo q50_hi q84_lo q84_hi".split())
        b.writerow(["axis", "lo", "hi", "count"])
        for (name, lo, hi, n), (x, u), (y, v, lines, ticks) in zip(PANELS, first, second):
            assert len(ticks) == n and np.max(abs(ticks-np.linspace(lo, hi, n))) < 1e-7
            delta = np.max(abs(x-y))
            residue = max(np.max(abs(c-np.rint(c))) for c in (u, v))
            assert delta < 2e-8 and residue < 1e-4
            assert np.array_equal(np.rint(u), np.rint(v))
            counts = np.rint(u).astype(int)
            assert min(counts) >= 0 and sum(counts) == 100000
            limits = lo + x * (hi-lo)
            q = np.quantile(np.repeat(limits, counts, axis=0), [.16, .5, .84], axis=0)
            a.writerow([name, len(counts), sum(counts), delta, residue,
                        *(lo + lines*(hi-lo)), *q.ravel()])
            if name in ("e", "E_deg"):
                for (l, h), c in zip(limits, counts):
                    b.writerow([name, f"{l:.10f}", f"{h:.10f}", c])
            print(name, len(counts), sum(counts), lo + lines*(hi-lo))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
