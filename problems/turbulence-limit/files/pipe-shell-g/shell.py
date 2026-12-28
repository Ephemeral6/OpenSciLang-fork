"""Validate Fortran sequential records and stream the nonduplicated velocity."""
import csv
import gzip
import struct

import numpy as np

from fetch import ORDER, RE, RADII, SHA, SIZES, NAMES, digest


def save(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def exact(f, n):
    raw = f.read(n)
    if len(raw) != n:
        raise ValueError("truncated record")
    return raw


def marker(f):
    return struct.unpack("<i", exact(f, 4))[0]


def records(f, n, size, block, checks):
    if struct.unpack("<6i", exact(f, 24)) != (16, n+1, 1, n, 1, 16):
        raise ValueError("unexpected dimensions")
    if n % block or size not in (4, 8):
        raise ValueError("invalid strip or precision")
    strip_bytes = (n+1)*size*block
    target = n*(n+1)*size
    parts = []
    count = 0
    buf = bytearray()
    while True:
        length = marker(f)
        left = abs(length)
        if not left or count+left > target:
            raise ValueError("wrong subrecord length")
        while left:
            take = min(left, strip_bytes-len(buf))
            buf.extend(exact(f, take))
            left -= take
            count += take
            if len(buf) == strip_bytes:
                v = np.frombuffer(buf, dtype="<f"+str(size)).reshape(block, n+1)
                if not np.isfinite(v).all() or not np.array_equal(v[:, 0], v[:, n]):
                    raise ValueError("nonfinite or inconsistent periodic column")
                yield np.array(v[:, :n], dtype=np.float64, order="C", copy=True)
                buf = bytearray()
        if marker(f) != (-1 if parts else 1)*abs(length):
            raise ValueError("wrong trailing marker")
        parts.append(length)
        if length > 0:
            break
    if count != target or f.read(1):
        raise ValueError("payload size mismatch")
    checks["subrecords"] = " ".join(map(str, parts))
    checks["checked_duplicate_rows"] = n


def shell(source, case, block, checks):
    i = ORDER.index(case)
    path = source/(case+".gz")
    assert digest(path) == SHA[i], "input digest changed"
    checks.update(case=case, source="planes/"+NAMES[i], sha256=SHA[i],
                  bytes=path.stat().st_size, n=SIZES[i], re_tau=RE[i], radius=RADII[i],
                  yplus=RE[i]*(1-RADII[i]))
    with gzip.open(path, "rb") as stream:
        yield from records(stream, SIZES[i], 8 if case == "G" else 4, block, checks)
