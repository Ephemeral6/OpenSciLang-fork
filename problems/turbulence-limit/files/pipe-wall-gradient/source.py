"""Retrieve the G radial grid and single cross-section from Sapienza."""
from pathlib import Path
from urllib.request import urlopen
import hashlib
import sys

BASE = "https://newton.dma.uniroma1.it/pipe/planes/Retau12000/"
GRID = "radial_grid_Retau12000.dat"
FIELD = "Uz_crosssection_Retau12000_00137.q.gz"


def digest(path):
    obj = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2**20), b""):
            obj.update(chunk)
    return obj.hexdigest()


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    for name, max_size in ((GRID, 2**20), (FIELD, 160*2**20)):
        path = out/name
        if not path.exists():
            partial = out/(name+".part")
            with urlopen(BASE+name, timeout=90) as conn, partial.open("wb") as tmp:
                while chunk := conn.read(2**20):
                    if tmp.tell()+len(chunk) > max_size:
                        raise ValueError("unexpected file size")
                    tmp.write(chunk)
                assert tmp.tell() == int(conn.headers["Content-Length"])
            with partial.open("rb") as f:
                assert f.read(2) == (b"# " if name == GRID else b"\x1f\x8b")
            partial.rename(path)
        print(name, path.stat().st_size, digest(path),flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
