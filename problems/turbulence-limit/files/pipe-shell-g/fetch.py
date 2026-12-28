"""Download the Sapienza shell snapshots as binary data, checking their digests."""
import hashlib
from pathlib import Path
import sys
import time
from urllib.request import Request, urlopen

BASE = "https://newton.dma.uniroma1.it/pipe/planes/"
ORDER = "BCDEFG"
SIZES = [768, 1792, 3072, 4608, 9216, 18432]
RE = [495.6, 1132.2, 1972., 3026.8, 6006.4, 12054.5]
RADII = [.98228586, .9921616, .9955005, .99700695, .9985032, .9993553]
NAMES = [f"Retau{k}/Uz_wallparallel_yp9_Retau{k}.q.gz" for k in (500,1140,2000,3000,6000)]
NAMES += ["Retau12000/Uz_wallparallel_yp8_Retau12000_00137.q.gz"]
# Compare against 9410, stream_summary.txt.
SHA = """492d7047bd12bea2f3e4c18fba7b6ab83adc1f81e5e780a41bbc14f615fc79ab
da3130e2afcf9f684d4ba5211885e9d92b2b257165ca0aa6a6609e94cb26e1c2
e02310ffab43cf65ae9b6245e835bd64fe937189a52647b4c7f55be4cb28637b
cb3cc91f235129fbddef2beacdebad5e1efa2c9b03139f3a77267c15f752da80
4a86244b23c4f5cab22f3e37e254477307e6fedb092d35fbc2a13b219b98f623
478eb586ea69a3f39624bfead766599194ec65cc035c9ad87ce92786a3818a1d""".split()


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def fetch(out, case):
    i = ORDER.index(case)
    url = BASE+NAMES[i]
    path = out/(case+".gz")
    if path.exists():
        assert digest(path) == SHA[i]
        return
    temp = out/(case+".part")
    for trial in range(5):
        start = temp.stat().st_size if temp.exists() else 0
        try:
            req = Request(url, headers={"Range": f"bytes={start}-"} if start else {})
            with urlopen(req, timeout=90) as response:
                status = response.status
                if status == 206:
                    assert response.headers["Content-Range"].startswith(f"bytes {start}-")
                else:
                    assert status == 200
                    start = 0
                total = start+int(response.headers["Content-Length"])
                assert 100000 < total < 3_000_000_000
                print(case, "start", start, "bytes", total, flush=True)
                with temp.open("ab" if start else "wb") as f:
                    while f.tell() < total:
                        block = response.read(min(2**20, total-f.tell()))
                        if not block:
                            raise OSError("short read")
                        if f.tell() == 0:
                            assert block[:2] == b"\x1f\x8b"
                        f.write(block)
                        if f.tell() % (128*2**20) < len(block):
                            print(case, f.tell(), flush=True)
            assert temp.stat().st_size == total
            assert digest(temp) == SHA[i], "archive digest changed"
            temp.rename(path)
            print(case, "verified", SHA[i], flush=True)
            return
        except OSError as e:
            print(case, type(e).__name__, e, flush=True)
            if trial == 4:
                raise
            time.sleep(2**trial)


if __name__ == "__main__":
    target = Path(sys.argv[1])
    target.mkdir(parents=True, exist_ok=True)
    for case in (sys.argv[2] if len(sys.argv) > 2 else ORDER):
        fetch(target, case)
