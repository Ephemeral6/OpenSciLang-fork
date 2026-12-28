"""Read numeric geometry in the two Fig. 6 panels in arXiv:2407.14104v1.
Persist only local positions for the subsequent diagnostics.
"""
from pathlib import Path
import hashlib
import re
import sys
import numpy as np
from pypdf import PdfReader

PRE = "81bfc9084c005f89f913a2148de989e6d7a7748e09ee8ad82818c4c2fbe874a4"
FINAL = "7c4a23dc66b0dcb93d0df642cc4c2dee8c7999e820564a007ea783d63c81b97d"


def panel(page, key):
    text = page["/Resources"]["/XObject"][key].get_object().get_data().decode("latin1")
    def colors(tag):
        return list(re.finditer(r"(?m)^([.0-9]+ [.0-9]+ [.0-9]+) "+tag+"$", text))[1:7]
    markers, curves = colors("rg"), colors("RG")
    assert len(markers) == len(curves) == 6
    result = {}
    y_ticks = np.array(re.findall(r"402\.5 ([0-9.]+) m\n434 \1 l", text[:markers[0].start()]), float)
    assert np.array_equal(y_ticks, [329, 550.5, 772, 993.5, 1214.5, 1436, 1657.5])
    result["ticks"] = np.array(re.findall(r"([0-9.]+) 329 m\n\1 360\.5 l", text[:markers[0].start()]), float)
    for j, (m, c) in enumerate(zip(markers, curves)):
        assert m.group(1) == c.group(1)
        copies = text[m.end():curves[0].start()].split("\nf\n")[:6]
        first = np.array([list(map(float, re.search(r"([-.0-9]+) ([-.0-9]+) m", s).groups()))
                          for s in copies])
        assert first.shape == (6, 2)
        # Each symbol is translated without changing its shape. The first
        # vertex need not be its center. Only within-row differences are used.
        points = text[c.end():].split("\nS\n")[0]
        line = np.array(re.findall(r"([-.0-9]+) ([-.0-9]+) [lm]", points), float)
        result["mark"+str(j)] = first
        result["line"+str(j)] = line
    return result


def main(pre, journal, output):
    for file, digest in [(pre, PRE), (journal, FINAL)]:
        assert hashlib.sha256(file.read_bytes()).hexdigest() == digest
    p = PdfReader(pre).pages[9]
    output.mkdir(parents=True, exist_ok=True)
    a, b = panel(p, "/Im37"), panel(p, "/Im38")
    for j in range(6):
        assert np.array_equal(a[f"mark{j}"][:, 1], b[f"mark{j}"][:, 1])
    for side, data in zip(("a", "b"), (a, b)):
        print(side, data["ticks"], [len(data[f"line{j}"]) for j in range(6)])
        np.savez(output/(side+".npz"), **data)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
