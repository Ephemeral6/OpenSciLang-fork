"""Independent HTTP Range ZIP reader and GeoTIFF decoder for Zenodo 4922393 (Meng et al., 2021).
Low memory, single-threaded, timeout=25 on every HTTP call. Zero local paths.
"""
import hashlib
import io
import re
import struct
import zipfile
import numpy as np
import requests
import tifffile

V3_URL = "https://zenodo.org/api/records/4922393/files/SMC_V3.0.zip/content"
V2_URL = "https://zenodo.org/api/records/4922393/files/SMC_V2.0.zip/content"
TIMEOUT = 25


class HttpRangeFile(io.RawIOBase):
    def __init__(self, url, size=None):
        self.url = url
        self.pos = 0
        self.sess = requests.Session()
        if size is None:
            r = self.sess.head(url, allow_redirects=True, timeout=TIMEOUT)
            r.raise_for_status()
            size = int(r.headers["Content-Length"])
            self.url = r.url
        self.size = size
        self._cache_start = 0
        self._cache = b""

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        return self.pos

    def _get_range(self, start, end):
        for attempt in range(3):
            try:
                r = self.sess.get(
                    self.url,
                    headers={"Range": f"bytes={start}-{end - 1}"},
                    timeout=TIMEOUT,
                )
                r.raise_for_status()
                return r.content
            except requests.RequestException:
                if attempt == 2:
                    raise

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        if n <= 0 or self.pos >= self.size:
            return b""
        end = min(self.pos + n, self.size)
        if self._cache_start <= self.pos and end <= self._cache_start + len(self._cache):
            s = self.pos - self._cache_start
            out = self._cache[s : s + (end - self.pos)]
            self.pos = end
            return out
        # If reading near EOF (ZIP central directory), cache the tail 128 KB in one request
        if self.pos >= max(0, self.size - 131072):
            c_start = max(0, self.size - 131072)
            data = self._get_range(c_start, self.size)
            self._cache_start = c_start
            self._cache = data
            s = self.pos - c_start
            out = data[s : s + (end - self.pos)]
            self.pos += len(out)
            return out
        fetch_end = min(self.size, end + 65536) if (end - self.pos) < 65536 else end
        data = self._get_range(self.pos, fetch_end)
        self._cache_start = self.pos
        self._cache = data
        out = data[: end - self.pos]
        self.pos += len(out)
        return out


def col_diff_ratio(arr, mask, groups_a, groups_b):
    # horizontal adjacent differences grouped by left column index mod 10
    valid = mask[:, :-1] & mask[:, 1:]
    diffs = np.abs(arr[:, 1:] - arr[:, :-1])
    w = arr.shape[1] - 1
    cols_mod = np.arange(w) % 10
    ga = np.isin(cols_mod, groups_a)[None, :] & valid
    gb = np.isin(cols_mod, groups_b)[None, :] & valid
    return float(diffs[ga].mean() / diffs[gb].mean())


def parse_envi_hdr(text):
    d = {}
    for line in text.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            d[k.strip().lower()] = v.strip()
    return d


def read_v3_month(zf, name):
    raw = zf.read(name)
    sha = hashlib.sha256(raw).hexdigest()
    with tifffile.TiffFile(io.BytesIO(raw)) as tf:
        page = tf.pages[0]
        arr = page.asarray()
        tie = page.tags["ModelTiepointTag"].value if "ModelTiepointTag" in page.tags else None
        scale = page.tags["ModelPixelScaleTag"].value if "ModelPixelScaleTag" in page.tags else None
        meta = (str(page.dtype), page.shape, str(page.compression), page.is_tiled, "GDAL_NODATA" in page.tags, tie, scale)
    return arr, sha, meta


def find_member(names, yyyymm, ext=".tif"):
    ym_us = f"{yyyymm[:4]}_{yyyymm[4:]}"
    hits = [n for n in names if (yyyymm in n or ym_us in n) and n.lower().endswith(ext)]
    return hits[0] if hits else None


def main():
    print("Opening SMC_V3.0.zip via HTTP Range...")
    f3 = HttpRangeFile(V3_URL)
    zf3 = zipfile.ZipFile(f3)
    n3 = zf3.namelist()
    m3_months = sorted({m.group(1) + m.group(2) for n in n3 for m in [re.search(r"(20\d{2})_(\d{2})", n)] if m and n.lower().endswith(".tif")})
    print(f"V3 entries={len(n3)}, unique monthly tifs={len(m3_months)}, range={m3_months[0]}..{m3_months[-1]}")

    print("Opening SMC_V2.0.zip via HTTP Range...")
    f2 = HttpRangeFile(V2_URL)
    zf2 = zipfile.ZipFile(f2)
    n2 = zf2.namelist()
    m2_months = sorted({m.group(1) + m.group(2) for n in n2 for m in [re.search(r"(20\d{2})_(\d{2})", n)] if m and not n.lower().endswith(".hdr") and not n.endswith("/")})
    print(f"V2 entries={len(n2)}, unique monthly rasters={len(m2_months)}, range={m2_months[0]}..{m2_months[-1]}")

    # 1. V3 2012-06, 2012-07, 2015-07 (cached)
    cache = {}
    def get_v3(ym):
        if ym not in cache:
            cache[ym] = read_v3_month(zf3, find_member(n3, ym))
        return cache[ym]

    arr_1206, sha_1206, meta_1206 = get_v3("201206")
    arr_1207, sha_1207, meta_1207 = get_v3("201207")
    arr_1507, sha_1507, meta_1507 = get_v3("201507")
    print(f"\nV3 2012-06 sha256={sha_1206[:16]}... meta={meta_1206}")
    print(f"V3 2012-07 sha256={sha_1207[:16]}... meta={meta_1207}")
    for lbl, a in [("2012-06", arr_1206), ("2012-07", arr_1207), ("2015-07", arr_1507)]:
        fin = np.isfinite(a)
        v = a[fin]
        print(f"V3 {lbl}: finite={fin.sum()}, mean={v.mean():.6f}, max={v.max():.6f}, >0.60={(v > 0.60).sum()}, >0.70={(v > 0.70).sum()}")

    m6 = np.isfinite(arr_1206)
    m7 = np.isfinite(arr_1207)
    lost = m6 & ~m7
    gained = ~m6 & m7
    # 4-neighbor valid in June
    nb4 = np.zeros_like(m6)
    nb4[1:-1, 1:-1] = m6[:-2, 1:-1] & m6[2:, 1:-1] & m6[1:-1, :-2] & m6[1:-1, 2:]
    print(f"2012 6->7: lost={lost.sum()}, gained={gained.sum()}, lost_with_4nb_in_june={(lost & nb4).sum()}")
    common = m6 & m7
    c6, c7 = arr_1206[common].mean(), arr_1207[common].mean()
    print(f"Common mask (n={common.sum()}): jun={c6:.6f}, jul={c7:.6f}, change={(c7/c6 - 1)*100:+.2f}%")
    print(f"Separate mask change: {(arr_1207[m7].mean()/arr_1206[m6].mean() - 1)*100:+.2f}%")
    print(f"Col diff ratio 2012-06 (0,5 vs rest): {col_diff_ratio(arr_1206, m6, [0, 5], [1,2,3,4,6,7,8,9]):.3f}")
    print(f"Col diff ratio 2012-07 (even vs odd): {col_diff_ratio(arr_1207, m7, [0,2,4,6,8], [1,3,5,7,9]):.3f}")

    # 2. V2 2015-07
    v2_hdr_name = find_member(n2, "201507", ".hdr")
    v2_dat_name = find_member(n2, "201507", ".tif")
    hdr_bytes = zf2.read(v2_hdr_name)
    hdr = parse_envi_hdr(hdr_bytes.decode("utf-8", errors="replace"))
    v2_raw = zf2.read(v2_dat_name)
    rows, cols = int(hdr["lines"]), int(hdr["samples"])
    v2_arr = np.frombuffer(v2_raw, dtype="<f4").reshape((rows, cols))
    zero = v2_arr == 0
    pos = v2_arr > 0
    print(f"\nV2 2015-07: hdr_len={len(hdr_bytes)}, shape={v2_arr.shape}, zero={zero.sum()}, pos={pos.sum()}, pos_mean={v2_arr[pos].mean():.6f}, max={v2_arr.max():.6f}, >0.60={(v2_arr>0.60).sum()}, eq_f32_06={(v2_arr==np.float32(0.6)).sum()}")
    print(f"V2 2015-07 even/odd ratio (zero=nodata): {col_diff_ratio(v2_arr, pos, [0,2,4,6,8], [1,3,5,7,9]):.3f}")
    print(f"V2 2015-07 even/odd ratio (keep zeros):  {col_diff_ratio(v2_arr, np.isfinite(v2_arr), [0,2,4,6,8], [1,3,5,7,9]):.3f}")
    m15 = np.isfinite(arr_1507)
    print(f"V2 pos without V3 2015-07: {(pos & ~m15).sum()}, max abs diff on common: {np.abs(arr_1507[pos & m15] - v2_arr[pos & m15]).max():.6f}")

    # 3. Seasonal check (2003, 2010, 2013, 2015, 2017)
    print("\nSeasonal V3 Jun->Jul (common mask):")
    for yr in ["2003", "2010", "2013", "2015", "2017"]:
        aj, _, _ = get_v3(f"{yr}06")
        al, _, _ = get_v3(f"{yr}07")
        mj, ml = np.isfinite(aj), np.isfinite(al)
        cm = mj & ml
        chg = (al[cm].mean() / aj[cm].mean() - 1) * 100
        print(f"  {yr}: jun_n={mj.sum()}, jul_n={ml.sum()}, common_chg={chg:+.2f}%")

    # 4. Persistence tracking for 2012-07 lost pixels (10,535)
    print("\nPersistence tracking of 2012-07 lost pixels:")
    for ym in ["201006", "201106", "201109", "201110", "201201", "201208", "201212", "201306", "201401", "201507", "201606", "201707", "201812"]:
        a, _, _ = get_v3(ym)
        mf = np.isfinite(a)
        still_miss = int((lost & ~mf).sum())
        recovered = int((lost & mf).sum())
        outside_new = int((mf & ~m7 & ~lost).sum())
        print(f"  {ym}: still_missing={still_miss} ({still_miss/lost.sum()*100:.1f}%), recovered={recovered}, outside_new={outside_new}")

    f3.sess.close()
    f2.sess.close()


if __name__ == "__main__":
    main()
