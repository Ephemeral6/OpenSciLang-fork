"""Range-read just the HDF5 metadata, grids and selected cylindrical surfaces.
Usage in this record assumes OpenTurbulence's three v1 Kaggle datasets.
Only a bounded byte range with validated 206 response is accepted.
"""
import hashlib
import json
from pathlib import Path
import sys
import time
from urllib.request import Request, urlopen
from urllib.error import HTTPError
from urllib.parse import urlsplit

import h5py
import numpy as np

API = "https://www.kaggle.com/api/v1/datasets/download/"
SIZE = {37700: 54386525244, 19000: 14508121660, 5300: 1816672572}
GRID = {37700: (384, 1921, 4608), 19000: (256, 1153, 3072), 5300: (192, 385, 1536)}
INDEX = {37700: 29, 19000: 27, 5300: 38}
COMP = ("u_r", "u_th", "u_z")


def fname(i):
    return f"fields_{i:08d}.h5"


def address(re, i):
    return API+f"datafluid/incompressible-pipe-flow-dns-reb{re}/"+fname(i)


class RangeFile:
    """Small seekable view for h5py. Temporary redirect URLs stay in memory."""
    block = 65536
    def __init__(self, re, i):
        self.endpoint = address(re, i)
        self.url = self.endpoint
        self.size = SIZE[re]
        self.chunks = {}
        self.pos = 0
        self.received = 0

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + offset
        if self.pos < 0:
            raise ValueError("negative seek")
        return self.pos

    def fetch(self, offset, length):
        if offset < 0 or length <= 0 or offset+length > self.size or length > 40*1024**2:
            raise ValueError("invalid request bounds")
        span = f"{offset}-{offset+length-1}"
        for attempt in range(3):
            try:
                request = Request(self.url, headers={"Range": "bytes="+span,
                                                     "Accept-Encoding": "identity"})
                with urlopen(request, timeout=100) as response:
                    if (response.status != 206 or
                            response.headers.get("Content-Range") != f"bytes {span}/{self.size}"):
                        raise ValueError(f"expected an exact range, got HTTP {response.status}")
                    uri = response.geturl()
                    if (urlsplit(uri).scheme != "https" or
                            urlsplit(uri).hostname not in ("www.kaggle.com","storage.googleapis.com")):
                        raise ValueError("unexpected download host")
                    data = response.read(length+1)
                    if len(data) != length:
                        raise OSError("short transfer")
                    self.received += length
                    self.url = uri
                    return data
            except HTTPError as exc:
                if exc.code not in (408, 429, 500, 502, 503, 504):
                    raise OSError(f"HTTP {exc.code}") from None
            except OSError:
                pass
            self.url = self.endpoint
            time.sleep(2**(attempt+1))
        raise OSError("incomplete transfer")

    def read(self, n):
        if not 0 <= n <= 2**20:
            raise ValueError("expected only grids and metadata in h5py")
        start = self.pos
        end = min(self.pos+n, self.size)
        blocks = []
        while self.pos < end:
            offset = (self.pos//self.block)*self.block
            if offset not in self.chunks:
                if len(self.chunks) >= 48:
                    raise ValueError("unexpected metadata volume")
                self.chunks[offset] = self.fetch(offset, min(self.size-offset, self.block))
            length = min(end-self.pos, self.block-(self.pos-offset))
            blocks.append(self.chunks[offset][self.pos-offset:self.pos-offset+length])
            self.pos += length
        assert 0 <= self.pos-start <= n
        return b"".join(blocks)

    def readinto(self, buf):
        data = self.read(len(buf))
        buf[:len(data)] = data
        return len(data)


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def inspect(remote, re):
    h, t, n = GRID[re]
    data = {}
    with h5py.File(remote, "r") as f:
        data["setup"] = {}
        for key, obj in f["setup"].items():
            if isinstance(obj, h5py.Dataset) and obj.size <= 16 and obj.dtype.kind in "if":
                data["setup"][key] = obj[:].ravel().tolist() if obj.ndim else [obj[()].item()]
        for key, size in [("r", h), ("z", n), ("th", t)]:
            d = f["grid"][key]
            assert d.shape == (size,) and d.dtype == np.dtype("<f4")
            x = d[:].astype(float)
            assert np.all(np.diff(x)>0)
            if key == "r":
                assert 0 < x[0] and x[-1] == 1
            elif key == "th":
                assert np.max(abs(x-np.linspace(0, 2*np.pi, t))) < 5e-7
            else:
                assert np.max(abs(x-10*np.pi*np.arange(n)/n)) < 2e-6
            data[key] = x.tolist()
        data["offsets"] = {}
        for key in COMP:
            d = f["fields"][key]
            assert d.shape == GRID[re] and d.dtype == np.dtype("<f4")
            assert d.chunks is None and d.compression is None and d.id.get_offset() is not None
            data["offsets"][key] = d.id.get_offset()
    data["shape"] = [h,t,n]
    return data


def get_slab(root, re, i, j):
    """j starts at the wall. The HDF5 radius axis goes outward."""
    remote = RangeFile(re, i)
    h,t,n = GRID[re]
    sub = root / str(re) / fname(i)[:-3]
    sub.mkdir(parents=True,exist_ok=True)
    meta = sub/"header.json"
    if not meta.exists():
        details = inspect(remote, re)
        meta.write_text(json.dumps(details,indent=1),encoding="utf8")
    details = json.loads(meta.read_text(encoding="utf8"))
    length = t*n*4
    assert 0 <= j < h
    print(re,i,"r",details["r"][h-1-j],"setup",details["setup"],flush=True)
    for key in COMP:
        pos = int(details["offsets"][key]) + length*(h-1-j)
        out = sub/f"{key}_{j}.f32"
        if not out.exists():
            raw = remote.fetch(pos, length)
            v = np.frombuffer(raw,dtype="<f4").reshape(t,n)
            assert np.all(np.isfinite(v)) and np.max(abs(v)) < 10
            assert np.max(abs(v[0]-v[-1])) < 1.e-5
            tmp = out.with_suffix(".part")
            tmp.write_bytes(raw)
            tmp.replace(out)
            print("saved",key, len(raw),digest(raw)[:14], flush=True)
        assert out.stat().st_size == length


def indices(root, re):
    entry=json.loads((root/f"catalog{re}.json").read_text(encoding="utf8"))
    assert entry["currentVersionNumber"]==1
    for name, size in entry["files"]:
        if name.endswith(".h5"):
            i = int(name[7:15])
            assert name == fname(i) and size == SIZE[re]
            yield i


if __name__=="__main__":
    folder = Path(sys.argv[1])
    for rb in (map(int, sys.argv[2:]) if sys.argv[2:] else SIZE):
        for i in indices(folder, rb):
            get_slab(folder, rb, i, INDEX[rb])
