"""Retrieve named public DNS data files from the Sapienza pipe flow database."""
from pathlib import Path
import gzip
import hashlib
import sys
from urllib.request import urlopen

ROOT = "https://newton.dma.uniroma1.it/pipe/"
CODES = {"C": "1140", "C_co": "1140", "B": "500", "C-L": "1140_L",
         "C-LL": "1140_LL", "D": "2000", "E": "3000", "F": "6000",
         "G": "12000", "G_co": "12000"}


def name(key):
    token = CODES[key]
    prefix = "cospec" if key.endswith("_co") else "specth"
    return f"spectra/Retau{token}/{prefix}_map_Retau{token}.dat.gz"


def download(folder, key):
    filename = name(key)
    path = folder/filename
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        with urlopen(ROOT+filename, timeout=90) as f, tmp.open("wb") as out:
            while chunk := f.read(1 << 20):
                out.write(chunk)
                if out.tell() > (450 << 20):
                    raise ValueError("download larger than expected")
        with gzip.open(tmp, "rb") as f:
            assert b"variables" in f.readline(800).lower()
        tmp.rename(path)
    with path.open("rb") as f:
        print(key, path.stat().st_size, hashlib.file_digest(f, "sha256").hexdigest(), flush=True)


if __name__ == "__main__":
    for key in sys.argv[2:] or CODES:
        try:
            download(Path(sys.argv[1]), key)
        except Exception as error:
            print(key, type(error).__name__, str(error), flush=True)
