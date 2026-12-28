"""Read three figures from Kervella, Thevenin & Lovis arXiv:1611.03495v3.
PDF input only. Use a scratch directory for the derived vector coordinates.
"""
import hashlib
from pathlib import Path
import re
import sys

import numpy as np
from pypdf import PdfReader


def xy(string, verbs):
    return np.array(re.findall(r"([-.0-9]+) ([-.0-9]+) ["+verbs+"]", string), dtype=float)


def main(path, folder):
    check = "e2806f32c5afe12bd1982e4da441627a8c0ca43260f00107e5a342a3a292ea73"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == check
    page = PdfReader(path).pages[3]
    data = page["/Resources"]["/XObject"]
    def read(i):
        s = data["/Im"+str(i)].get_object().get_data().decode("latin1")
        return " ".join(s.split())

    a, b, c = map(read, (1, 2, 3))
    # Fig. 1. Axis limits from the printed ticks. The blue symbols use
    # successive translations with a common origin at the center of /M0.
    assert [int(x) for x in re.findall(r"\((\d+)\) Tj ET", a.split("(Proxima)")[-1])] == list(range(40, 401, 40))
    box = np.fromstring(re.search(r"q ([.0-9 ]+) re W n", a).group(1), sep=" ")
    shifts = np.array(re.findall(r"1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm /M0 Do", a), dtype=float)
    red = xy(a.split("1 0 0 rg")[2].split("h B")[0], "c")
    assert shifts.shape == (10, 2) and red.shape == (8, 2)
    now = red.mean(axis=0)
    raw = np.vstack([now, shifts.cumsum(axis=0)])
    sky = [2., -3.] + (raw-box[:2])*[-5., 5.]/box[2:]
    tip = xy(a.split("1 0 0 rg")[-1], "ml")[0]
    arrow = (tip-now)*[-5., 5.]/box[2:]

    # Fig. 2. Locate the three groups of four grid polylines, not the orbit.
    # Each contains vertices at both frame edges and a fold between faces.
    parts = b.split(" SC")
    grid = np.array([xy(parts[k], "ml") for k in (5, 7, 9)])
    assert grid.shape == (3, 12, 2)
    blue = np.array(re.findall(r"1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm 0 -1.5 m", b), dtype=float)
    red2 = xy(parts[11].split("1 0 0 sc")[1].split("h B")[0], "c")
    assert red2.shape == (8, 2) and blue.shape == (10, 2)
    perspective = np.vstack([red2.mean(axis=0), blue])
    anchor = xy(parts[11].split(" l S")[0]+" l", "ml")[1]
    assert np.max(abs(xy(parts[25], "ml")[1]-perspective[0])) < .0001

    # Fig. 3. Both long polylines, including repeated final vertices.
    box3 = np.fromstring(re.search(r"q ([.0-9 ]+) re W n", c).group(1), sep=" ")
    paths = re.findall(r"/DeviceRGB cs ((?:[-.0-9]+ [-.0-9]+ [ml] )+)S", c)
    speed, dist = [((xy(s, "ml")-box3[:2])/box3[2:]) for s in paths if s.count(" l") > 10]
    assert (len(speed), len(dist)) == (91, 83)
    speed = speed*[650., .9]+[-100., .1]
    dist = dist*[650., 18.]+[-100., 0.]
    for values in (speed, dist):
        assert np.max(abs(10*values[:, 0]-np.rint(10*values[:, 0]))) < .0001
    folder.mkdir(parents=True, exist_ok=True)
    np.savez(folder/"plots.npz", sky=sky, arrow=arrow, grid=grid,
             perspective=perspective, anchor=anchor, speed=speed, dist=dist)
    print("markers", len(sky), len(perspective), "arrow", arrow, "grid", grid.shape)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
