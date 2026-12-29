"""Independent pure-stdlib verifier for PWT 9.1 vs 10.01 trade-share anomalies (a42c).

Reads pwt9.1.rda and pwt10.01.rda directly from CRAN source tarballs using a minimal
pure-stdlib R serialization (v2/v3 XDR) parser (no pyreadr/rpy2/author code required).
Set PWT_CACHE_DIR to reuse cached tarballs (otherwise downloads from CRAN into ./pwt_cache).
"""
import bz2
import gzip
import io
import lzma
import math
import os
import pathlib
import statistics
import struct
import tarfile
import urllib.request

# R serialization SXPTYPE constants
NILVALUE_SXP = 254
SYMSXP = 1
LISTSXP = 2
CHARSXP = 9
LGLSXP = 10
INTSXP = 13
REALSXP = 14
CPLXSXP = 15
STRSXP = 16
VECSXP = 19
RAWSXP = 24
REFSXP = 255
NAMESPACESXP = 249
GLOBALENV_SXP = 253
UNBOUNDVALUE_SXP = 252
MISSINGARG_SXP = 251
EMPTYENV_SXP = 242
BASEENV_SXP = 241
ALTREP_SXP = 238
ATTRLANGSXP = 240
ATTRLISTSXP = 239
PACKED_FRAME_SXP = 243
CLASSREFSXP = 246
GENERICREFSXP = 247
PERSISTSXP = 248
EXTPTRSXP = 22
S4SXP = 25

NA_INT = -2147483648
NA_REAL_BITS = 0x7FF00000000007A2


def decompress_rdata(raw):
    if raw[:2] == b"\x1f\x8b":
        return gzip.decompress(raw)
    if raw[:3] == b"BZh":
        return bz2.decompress(raw)
    if raw[:6] == b"\xfd7zXZ\x00":
        return lzma.decompress(raw)
    return raw


class RDataReader:
    def __init__(self, data):
        self.buf = io.BytesIO(data)
        self.refs = []
        # Header: "RDX2\n" or "RDX3\n" or "X\n"
        magic = self.buf.read(5)
        if magic.startswith(b"RDX"):
            fmt = self.buf.read(1)
            assert fmt == b"X", f"expected XDR format, got {fmt!r}"
            nl = self.buf.read(1)
            assert nl == b"\n", f"expected newline, got {nl!r}"
        elif magic.startswith(b"X\n"):
            self.buf.seek(2)
        else:
            raise ValueError(f"Unsupported RData magic: {magic!r}")
        self.version = self.read_int()
        self.writer_ver = self.read_int()
        self.min_ver = self.read_int()
        if self.version >= 3:
            enc_len = self.read_int()
            self.encoding = self.buf.read(enc_len).decode("ascii", errors="replace")
        else:
            self.encoding = "latin1"

    def read_int(self):
        return struct.unpack(">i", self.buf.read(4))[0]

    def read_uint(self):
        return struct.unpack(">I", self.buf.read(4))[0]

    def read_length(self):
        n = self.read_int()
        if n == -1:
            hi, lo = struct.unpack(">II", self.buf.read(8))
            return (hi << 32) | lo
        return n

    def read_obj(self):
        flags = self.read_uint()
        stype = flags & 0xFF
        has_attr = bool(flags & (1 << 9))
        has_tag = bool(flags & (1 << 10))
        levels = flags >> 12

        if stype == REFSXP:
            idx = flags >> 8
            if idx == 0:
                idx = self.read_int()
            return self.refs[idx - 1]
        if stype in (NILVALUE_SXP, GLOBALENV_SXP, UNBOUNDVALUE_SXP, MISSINGARG_SXP, EMPTYENV_SXP, BASEENV_SXP):
            return None
        if stype == SYMSXP:
            val = self.read_obj()
            self.refs.append(val)
            return val
        if stype == CHARSXP:
            n = self.read_int()
            if n == -1:
                return None
            raw = self.buf.read(n)
            # UTF-8 flag is bit 3 of levels (0x08), latin1 is 0x04
            if levels & 0x08:
                return raw.decode("utf-8", errors="replace")
            if levels & 0x04:
                return raw.decode("latin1")
            return raw.decode("utf-8", errors="replace")
        if stype == LISTSXP:
            attrs = self.read_attrs() if has_attr else {}
            tag = self.read_obj() if has_tag else None
            car = self.read_obj()
            cdr = self.read_obj()
            if cdr is None:
                return [(tag, car, attrs)]
            if isinstance(cdr, list):
                return [(tag, car, attrs)] + cdr
            return [(tag, car, attrs), ("_cdr", cdr, {})]
        if stype == LGLSXP:
            n = self.read_length()
            vals = struct.unpack(f">{n}i", self.buf.read(4 * n))
            arr = [None if v == NA_INT else bool(v) for v in vals]
            attrs = self.read_attrs() if has_attr else {}
            return (arr, attrs) if attrs else arr
        if stype == INTSXP:
            n = self.read_length()
            vals = struct.unpack(f">{n}i", self.buf.read(4 * n))
            arr = [None if v == NA_INT else v for v in vals]
            attrs = self.read_attrs() if has_attr else {}
            return (arr, attrs) if attrs else arr
        if stype == REALSXP:
            n = self.read_length()
            raw = self.buf.read(8 * n)
            arr = []
            for i in range(n):
                chunk = raw[8 * i:8 * i + 8]
                bits = struct.unpack(">Q", chunk)[0]
                if bits == NA_REAL_BITS:
                    arr.append(None)
                else:
                    v = struct.unpack(">d", chunk)[0]
                    arr.append(None if math.isnan(v) else v)
            attrs = self.read_attrs() if has_attr else {}
            return (arr, attrs) if attrs else arr
        if stype == STRSXP:
            n = self.read_length()
            arr = [self.read_obj() for _ in range(n)]
            attrs = self.read_attrs() if has_attr else {}
            return (arr, attrs) if attrs else arr
        if stype == VECSXP:
            n = self.read_length()
            arr = [self.read_obj() for _ in range(n)]
            attrs = self.read_attrs() if has_attr else {}
            return (arr, attrs) if attrs else arr
        if stype == RAWSXP:
            n = self.read_length()
            raw = self.buf.read(n)
            attrs = self.read_attrs() if has_attr else {}
            return (raw, attrs) if attrs else raw
        if stype == ALTREP_SXP:
            info = self.read_obj()
            state = self.read_obj()
            attr = self.read_obj()
            return (info, state, attr)
        raise ValueError(f"Unsupported R SXPTYPE={stype} (flags={flags:#x})")

    def read_attrs(self):
        raw_list = self.read_obj()
        out = {}
        if isinstance(raw_list, list):
            for tag, car, _ in raw_list:
                if tag is not None:
                    out[tag] = car
        return out


def unpack_dataframe(obj):
    assert isinstance(obj, tuple) and len(obj) == 2, f"Expected df tuple, got {type(obj)}"
    cols, attrs = obj
    names = attrs["names"]
    df = {}
    for nm, col in zip(names, cols):
        if isinstance(col, tuple) and len(col) == 2:
            arr, cattrs = col
            if "levels" in cattrs and isinstance(cattrs["levels"], list):
                lvls = cattrs["levels"]
                arr = [None if v is None else lvls[v - 1] for v in arr]
            df[nm] = arr
        else:
            df[nm] = col
    return df


def load_pwt_from_tarball(tar_path, member_name):
    with tarfile.open(tar_path, "r:gz") as tf:
        raw = tf.extractfile(member_name).read()
    rdr = RDataReader(decompress_rdata(raw))
    top = rdr.read_obj()
    # top is pairlist [(obj_name, df_obj, attrs), ...]
    for tag, val, _ in top:
        if isinstance(val, tuple) and "names" in val[1]:
            return tag, unpack_dataframe(val), rdr.version
    raise ValueError(f"No data.frame found in {member_name}")


def index_df(df):
    idx = {}
    n = len(df["isocode"])
    for i in range(n):
        idx[(df["isocode"][i], int(df["year"][i]))] = i
    return idx


def screen_low_csh_x(df, thresh_log10=2.5):
    by_iso = {}
    n = len(df["isocode"])
    for i in range(n):
        iso = df["isocode"][i]
        yr = int(df["year"][i])
        v = df["csh_x"][i]
        if v is not None and v > 0:
            by_iso.setdefault(iso, []).append((yr, v))
    hits = []
    for iso, rows in sorted(by_iso.items()):
        med = statistics.median([v for _, v in rows])
        cutoff = med / (10.0 ** thresh_log10)
        for yr, v in sorted(rows):
            if v < cutoff:
                hits.append((iso, yr, v, med, math.log10(med / v)))
    return hits


def main():
    cache = pathlib.Path(os.environ.get("PWT_CACHE_DIR", "pwt_cache"))
    cache.mkdir(parents=True, exist_ok=True)
    for nm, u in [
        ("pwt9_9.1-0.tar.gz", "https://cran.r-project.org/src/contrib/pwt9_9.1-0.tar.gz"),
        ("pwt10_10.01-0.tar.gz", "https://cran.r-project.org/src/contrib/pwt10_10.01-0.tar.gz"),
    ]:
        p = cache / nm
        if not p.exists():
            req = urllib.request.Request(u, headers={"User-Agent": "OpenSciLang-Verifier/1.0"})
            with urllib.request.urlopen(req, timeout=60) as r:
                p.write_bytes(r.read())

    name9, d9, v9 = load_pwt_from_tarball(cache / "pwt9_9.1-0.tar.gz", "pwt9/data/pwt9.1.rda")
    name10, d10, v10 = load_pwt_from_tarball(cache / "pwt10_10.01-0.tar.gz", "pwt10/data/pwt10.01.rda")
    print(f"=== 1. LOADED CRAN RDA (pure-stdlib RData XDR parser) ===")
    print(f"  {name9} (RData v{v9}): rows={len(d9['isocode'])}, cols={len(d9)}, has_i_outlier={'i_outlier' in d9}")
    print(f"  {name10} (RData v{v10}): rows={len(d10['isocode'])}, cols={len(d10)}, has_i_outlier={'i_outlier' in d10}")
    print(f"  d10 outlier/flag cols: {[k for k in d10 if 'out' in k.lower() or 'flag' in k.lower() or k.startswith('i_')]}")

    i9 = index_df(d9)
    i10 = index_df(d10)

    # Positive control: USA & DEU 2000-2005
    print("\n=== 2. POSITIVE CONTROLS (USA, DEU csh_x & log10 ratio) ===")
    for iso in ("USA", "DEU"):
        ratios = []
        for yr in range(2000, 2006):
            x9 = d9["csh_x"][i9[(iso, yr)]]
            x10 = d10["csh_x"][i10[(iso, yr)]]
            ratios.append(math.log10(x9 / x10))
        print(f"  {iso} 2000-2005: max|log10(9.1/10.01)|={max(abs(r) for r in ratios):.4f}, sample_2000=({d9['csh_x'][i9[(iso,2000)]]:.5f}, {d10['csh_x'][i10[(iso,2000)]]:.5f})")

    # IRQ 1985-2007
    print("\n=== 3. IRAQ (IRQ) 1985-2007 ===")
    print(f"  {'yr':>4s}  {'csh_x_9.1':>11s}  {'csh_x_10.01':>11s}  {'csh_m_10.01':>11s}  {'xr_10.01':>10s}  {'log10(x9/x10)':>13s}  {'log10(xr/.311)':>14s}  {'diff':>7s}  {'i_out10':>8s}")
    for yr in range(1985, 2008):
        r9 = i9.get(("IRQ", yr))
        r10 = i10.get(("IRQ", yr))
        x9 = d9["csh_x"][r9] if r9 is not None else None
        x10 = d10["csh_x"][r10] if r10 is not None else None
        m10 = d10["csh_m"][r10] if r10 is not None else None
        xr10 = d10["xr"][r10] if r10 is not None else None
        out10 = d10["i_outlier"][r10] if (r10 is not None and "i_outlier" in d10) else None
        lr = math.log10(x9 / x10) if (x9 and x10 and x9 > 0 and x10 > 0) else float("nan")
        lx = math.log10(xr10 / 0.311) if (xr10 and xr10 > 0) else float("nan")
        diff = lr - lx
        print(f"  {yr:4d}  {x9:11.3e}  {x10:11.3e}  {m10:11.3e}  {xr10:10.4f}  {lr:13.4f}  {lx:14.4f}  {diff:7.4f}  {str(out10):>8s}")

    # Full-database screen
    print("\n=== 4. FULL-DATABASE SCREEN (csh_x < country_median / 10^2.5) ===")
    h9 = screen_low_csh_x(d9, 2.5)
    h10 = screen_low_csh_x(d10, 2.5)
    print(f"  pwt9.1 hits ({len(h9)}): {[(iso, yr) for iso, yr, *_ in h9]}")
    print(f"  pwt10.01 hits ({len(h10)}): {[(iso, yr) for iso, yr, *_ in h10]}")
    s9 = {(iso, yr) for iso, yr, *_ in h9}
    s10 = {(iso, yr) for iso, yr, *_ in h10}
    print(f"  only in 10.01 ({len(s10 - s9)}): {sorted(s10 - s9)}")
    print(f"  only in 9.1 ({len(s9 - s10)}): {sorted(s9 - s10)}")

    # Check i_outlier & pl_x / pl_m for flagged anomalies in 10.01
    print("\n=== 5. DETAIL & i_outlier CHECK ON FLAGGED 10.01 ANOMALIES ===")
    for iso, yr, v, med, logdrop in h10:
        r10 = i10[(iso, yr)]
        r9 = i9.get((iso, yr))
        o9 = d9["i_outlier"][r9] if (r9 is not None and "i_outlier" in d9) else "n/a"
        o10 = d10["i_outlier"][r10] if "i_outlier" in d10 else "n/a"
        plx10 = d10["pl_x"][r10]
        plm10 = d10["pl_m"][r10]
        print(f"  {iso} {yr}: csh_x10={v:.3e} med={med:.4f} drop=10^{logdrop:.2f} | i_out9={o9} i_out10={o10} | pl_x10={plx10} pl_m10={plm10}")

    # ZWE 1954-1965
    print("\n=== 6. ZIMBABWE (ZWE) 1954-1965 ===")
    for yr in range(1954, 1966):
        r9, r10 = i9.get(("ZWE", yr)), i10.get(("ZWE", yr))
        x9 = d9["csh_x"][r9] if r9 is not None else None
        x10 = d10["csh_x"][r10] if r10 is not None else None
        o10 = d10["i_outlier"][r10] if (r10 is not None and "i_outlier" in d10) else "n/a"
        print(f"  {yr}: 9.1={x9:.4e}  10.01={x10:.4e}  i_out10={o10}")

    # GEO 1992-1996
    print("\n=== 7. GEORGIA (GEO) 1992-1996 ===")
    for yr in range(1992, 1997):
        r9, r10 = i9.get(("GEO", yr)), i10.get(("GEO", yr))
        x9 = d9["csh_x"][r9] if r9 is not None else None
        x10 = d10["csh_x"][r10] if r10 is not None else None
        o10 = d10["i_outlier"][r10] if (r10 is not None and "i_outlier" in d10) else "n/a"
        print(f"  {yr}: 9.1={x9:.4e}  10.01={x10:.4e}  i_out10={o10}")

    # Check VNM 1970-1973 and VEN 2016-2019 context
    print("\n=== 8. BONUS CONTEXT: VNM 1970-1973 & VEN 2016-2019 ===")
    for iso, yrs in [("VNM", range(1970, 1974)), ("VEN", range(2016, 2020))]:
        for yr in yrs:
            r9, r10 = i9.get((iso, yr)), i10.get((iso, yr))
            x9 = d9["csh_x"][r9] if r9 is not None else None
            x10 = d10["csh_x"][r10] if r10 is not None else None
            o10 = d10["i_outlier"][r10] if (r10 is not None and "i_outlier" in d10) else "n/a"
            xr10 = d10["xr"][r10] if r10 is not None else None
            print(f"  {iso} {yr}: 9.1={str(f'{x9:.4e}' if x9 is not None else 'n/a'):>11s}  10.01={str(f'{x10:.4e}' if x10 is not None else 'n/a'):>11s}  xr10={xr10}  i_out10={o10}")

    print("\nALL CHECKS DONE.")


if __name__ == "__main__":
    main()
