"""Optional check: python extract.py article.pdf (PyMuPDF 1.25.3).

Original PDF: https://www.nature.com/articles/ncomms5164.pdf
Read vector geometry only. Keep proof.py alongside this script.
"""
import hashlib
import math
import sys
from pathlib import Path

import pymupdf
from proof import A, B, C

SHA256 = "9f3b8fc14208f4236d347ee982a2ab4e9c57ba03294aeb3f1e355e71fe93f874"


def bearings(paths, ring_index, n):
    ring = paths[ring_index]["rect"]
    values = []
    # Each filled marker is followed by its stroke. PDF page y grows down.
    for i in range(ring_index + 1, ring_index + 2*n, 2):
        dot = paths[i]["rect"]
        east = (dot.x0 + dot.x1 - ring.x0 - ring.x1) / ring.width
        north = (ring.y0 + ring.y1 - dot.y0 - dot.y1) / ring.height
        if paths[i]["type"] != "f" or not 0.85 < math.hypot(east, north) < 1.15:
            raise ValueError(f"Unexpected marker at path {i}")
        values.append(math.degrees(math.atan2(east, north)) % 360)
    return sorted(values)


def main(filename):
    data = Path(filename).read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        sys.exit("PDF hash mismatch. Use the original publisher PDF.")
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        paths = doc[5].get_drawings()
    panels = [("5a left", 13, A), ("5a right", 45, (124, 158, 163, 175, 175, 189, 232)),
              ("5b left", 77, B), ("5b right", 105, C)]
    for label, index, expected in panels:
        angles = bearings(paths, index, len(expected))
        rounded = tuple(round(x) % 360 for x in angles)
        print(label, [round(x, 3) for x in angles], "->", rounded)
        if rounded != expected:
            sys.exit(f"Unexpected centers in {label}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python extract.py article.pdf")
    main(sys.argv[1])
