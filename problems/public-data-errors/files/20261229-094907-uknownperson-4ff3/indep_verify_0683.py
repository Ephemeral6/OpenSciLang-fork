"""Independent verification of public-data-errors/20261226-150928-ephemeral6-0683.

Downloads CRAN pwt10 10.0-0 (Archive) and 10.01-0 source tarballs (CC BY 4.0 data; GPL pkg),
parses RData (XDR v2/v3) using pure Python standard library (zero third-party dependencies),
and queries World Bank API PA.NUS.FCRF (SDN 2008-2019). No author scripts executed.
"""
import bz2
import gzip
import hashlib
import io
import json
import lzma
import math
import statistics
import struct
import tarfile
import urllib.request
from pathlib import Path

URLS = {
    "10.0": "https://cran.r-project.org/src/contrib/Archive/pwt10/pwt10_10.0-0.tar.gz",
    "10.01": "https://cran.r-project.org/src/contrib/pwt10_10.01-0.tar.gz",
}
WB_URL = "https://api.worldbank.org/v2/country/SDN/indicator/PA.NUS.FCRF?date=2008:2019&format=json&per_page=100"

# Minimal RData (XDR format v2/v3) reader for data.frames with num/int/str/factor columns
NILVALUE_SXP, CHARSXP, LGLSXP, INTSXP, REALSXP, CPLXSXP, STRSXP, VECSXP, LISTSXP, SYMSXP = 254, 9, 10, 13, 14, 15, 16, 19, 2, 1
TAG_MASK, OBJ_MASK, ATTR_MASK, REFSXP = 1 << 10, 1 << 8, 1 << 9, 255

class RDataReader:
    def __init__(self, data: bytes):
        self.buf = data
        self.pos = 0
        self.refs = []

    def u32(self) -> int:
        v = struct.unpack_from(">I", self.buf, self.pos)[0]
        self.pos += 4
        return v

    def raw(self, n: int) -> bytes:
        out = self.buf[self.pos:self.pos + n]
        self.pos += n
        return out

    def read_header(self):
        # RData header: "RDX2\nX\n" or "RDX3\nX\n" (7 bytes), then 3 uint32s (+ encoding for v3)
        if self.buf[:7] in (b"RDX2\nX\n", b"RDX3\nX\n"):
            self.pos = 7
        elif self.buf[:5] in (b"RDX2\n", b"RDX3\n"):
            self.pos = 5
            if self.buf[self.pos:self.pos + 2] == b"X\n":
                self.pos += 2
        else:
            raise ValueError(f"Unsupported non-XDR RData: {self.buf[:12]!r}")
        fmt_ver = self.u32()
        writer_ver = self.u32()
        min_ver = self.u32()
        if fmt_ver >= 3:
            enc_len = self.u32()
            self.raw(enc_len)  # native encoding string
        return fmt_ver

    def read_length(self) -> int:
        n = struct.unpack_from(">i", self.buf, self.pos)[0]
        self.pos += 4
        if n == -1:
            return struct.unpack_from(">q", self.buf, self.pos)[0] if (self._skip(0) or True) else 0
        return n

    def _read_len(self) -> int:
        n = struct.unpack_from(">i", self.buf, self.pos)[0]
        self.pos += 4
        if n == -1:
            hi, lo = self.u32(), self.u32()
            return (hi << 32) | lo
        return n

    def read_obj(self):
        flags = self.u32()
        sxptype = flags & 0xFF
        has_attr = bool(flags & ATTR_MASK)
        has_tag = bool(flags & TAG_MASK)
        is_obj = bool(flags & OBJ_MASK)

        if sxptype == NILVALUE_SXP:
            return None
        if sxptype == REFSXP:
            idx = flags >> 8
            if idx == 0:
                idx = self.u32()
            return self.refs[idx - 1]
        if sxptype == 253:  # BASEENV_SXP / GLOBALENV_SXP
            return None
        if sxptype == 251:  # UNBOUNDVALUE_SXP
            return None
        if sxptype == 252:  # MISSINGARG_SXP
            return None
        if sxptype == SYMSXP:
            name = self.read_obj()
            self.refs.append(name)
            return name
        if sxptype == CHARSXP:
            n = struct.unpack_from(">i", self.buf, self.pos)[0]
            self.pos += 4
            if n == -1:
                return None
            return self.raw(n).decode("utf-8", errors="replace")
        if sxptype == LISTSXP:
            if has_attr:
                _ = self.read_pairlist_dict()
            tag = self.read_obj() if has_tag else None
            car = self.read_obj()
            cdr = self.read_obj()
            return (tag, car, cdr)
        if sxptype == 238:  # ALTREP_SXP
            info = self.read_obj()
            state = self.read_obj()
            attr = self.read_obj()
            return ("ALTREP", info, state, attr)
        if sxptype == LGLSXP:
            n = self._read_len()
            vals = struct.unpack_from(f">{n}i", self.buf, self.pos)
            self.pos += 4 * n
            out = [None if v == -2147483648 else bool(v) for v in vals]
            attrs = self.read_attrs() if has_attr else {}
            return (out, attrs) if attrs else out
        if sxptype == INTSXP:
            n = self._read_len()
            vals = struct.unpack_from(f">{n}i", self.buf, self.pos)
            self.pos += 4 * n
            out = [None if v == -2147483648 else v for v in vals]
            attrs = self.read_attrs() if has_attr else {}
            return (out, attrs) if attrs else out
        if sxptype == REALSXP:
            n = self._read_len()
            vals = struct.unpack_from(f">{n}d", self.buf, self.pos)
            self.pos += 8 * n
            out = [None if math.isnan(v) else v for v in vals]
            attrs = self.read_attrs() if has_attr else {}
            return (out, attrs) if attrs else out
        if sxptype == STRSXP:
            n = self._read_len()
            out = [self.read_obj() for _ in range(n)]
            attrs = self.read_attrs() if has_attr else {}
            return (out, attrs) if attrs else out
        if sxptype == VECSXP:
            n = self._read_len()
            out = [self.read_obj() for _ in range(n)]
            attrs = self.read_attrs() if has_attr else {}
            return (out, attrs) if attrs else out
        # Handle ALTREP or unexpected types loudly
        raise ValueError(f"Unsupported SEXP type {sxptype} at pos {self.pos - 4} (flags={flags:#x})")

    def read_pairlist_dict(self):
        out = {}
        while True:
            flags = self.u32()
            sxptype = flags & 0xFF
            if sxptype == NILVALUE_SXP:
                break
            if sxptype != LISTSXP:
                raise ValueError(f"Expected LISTSXP in pairlist, got {sxptype} at {self.pos - 4}")
            has_attr = bool(flags & ATTR_MASK)
            has_tag = bool(flags & TAG_MASK)
            if has_attr:
                _ = self.read_pairlist_dict()
            tag = self.read_obj() if has_tag else None
            car = self.read_obj()
            out[tag] = car
        return out

    def read_attrs(self):
        return self.read_pairlist_dict()

def decode_altrep(obj):
    if isinstance(obj, tuple) and len(obj) == 4 and obj[0] == "ALTREP":
        _, info, state, alt_attr = obj
        # wrap_integer / wrap_real: state is LISTSXP (None, wrapped_vec, metadata)
        if isinstance(info, tuple) and len(info) >= 2 and str(info[1]).startswith("wrap_"):
            if isinstance(state, tuple) and len(state) >= 2:
                vals = state[1]
                # Extract factor levels from alt_attr pairlist chain if present
                attrs = {}
                cur = alt_attr
                while isinstance(cur, tuple) and len(cur) == 3:
                    k, v, cur = cur
                    if k is not None:
                        attrs[k] = v
                return (vals, attrs) if attrs else vals
        # compact_intseq: state is REALSXP [n, start, step]
        if isinstance(state, list) and len(state) >= 3 and all(v is not None for v in state[:3]):
            n, start, step = int(state[0]), int(state[1]), int(state[2])
            return [start + i * step for i in range(n)]
    return obj

def parse_rda_df(comp_bytes: bytes):
    if comp_bytes[:2] == b"\xfd7":
        raw = lzma.decompress(comp_bytes)
    elif comp_bytes[:2] == b"\x1f\x8b":
        raw = gzip.decompress(comp_bytes)
    elif comp_bytes[:2] == b"BZ":
        raw = bz2.decompress(comp_bytes)
    else:
        raw = comp_bytes
    rdr = RDataReader(raw)
    rdr.read_header()
    # Top level of .rda is a pairlist of named objects
    objs = rdr.read_pairlist_dict()
    name, obj = next(iter(objs.items()))
    cols, attrs = obj
    colnames = attrs["names"]
    if isinstance(colnames, tuple):
        colnames = colnames[0]
    df = {}
    for cn, col in zip(colnames, cols):
        col = decode_altrep(col)
        if isinstance(col, tuple) and len(col) == 2:
            vals, cattrs = col
            vals = decode_altrep(vals)
            levels = cattrs.get("levels")
            if levels is not None:
                if isinstance(levels, tuple):
                    levels = levels[0]
                vals = [None if v is None else levels[v - 1] for v in vals]
            df[cn] = vals
        else:
            df[cn] = col
    return name, df

def load_tarball(ver: str, cache_dir: Path | None = None):
    tgz_path = (cache_dir / f"pwt10_{ver}-0.tar.gz") if cache_dir else None
    if tgz_path and tgz_path.exists():
        data = tgz_path.read_bytes()
    else:
        req = urllib.request.Request(URLS[ver], headers={"User-Agent": "Mozilla/5.0 (OpenSciLangVerifier/1.0)"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            data = resp.read()
    sha16 = hashlib.sha256(data).hexdigest()[:16]
    rda_name = f"pwt{ver}.rda"
    meta = {}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
        for m in tf.getmembers():
            if m.name.endswith("/" + rda_name):
                gz_bytes = tf.extractfile(m).read()
            elif m.name.endswith("/DESCRIPTION") or m.name.endswith("/NEWS"):
                meta[m.name.split("/")[-1]] = tf.extractfile(m).read().decode("utf-8", errors="replace")
    obj_name, df = parse_rda_df(gz_bytes)
    n = len(df["year"])
    idx = {(df["isocode"][i], int(df["year"][i])): i for i in range(n)}
    return obj_name, df, idx, sha16, meta

def main():
    a_name, a_df, a_idx, a_sha, a_meta = load_tarball("10.0")
    b_name, b_df, b_idx, b_sha, b_meta = load_tarball("10.01")
    print(f"Loaded {a_name} (n={len(a_df['year'])}, tar_sha16={a_sha}) & {b_name} (n={len(b_df['year'])}, tar_sha16={b_sha})")
    print("--- 10.01 DESCRIPTION (Version/Date) ---")
    for line in b_meta.get("DESCRIPTION", "").splitlines():
        if line.startswith(("Package:", "Version:", "Date:", "Date/Publication:")):
            print(" ", line)
    if "NEWS" in b_meta:
        print("--- 10.01 NEWS ---")
        for line in b_meta["NEWS"].splitlines()[:20]:
            print(" ", line)

    print("\n=== [1] SDN 2008-2019 comparison (10.0 vs 10.01) ===")
    print("year | cgdpe_10.0  cgdpe_10.01  ratio | rgdpna_ratio | xr_10.0  xr_10.01 | i_out_10.0 i_out_10.01")
    for yr in range(2008, 2020):
        ia, ib = a_idx[("SDN", yr)], b_idx[("SDN", yr)]
        ca, cb = a_df["cgdpe"][ia], b_df["cgdpe"][ib]
        ra, rb = a_df["rgdpna"][ia], b_df["rgdpna"][ib]
        xa, xb = a_df["xr"][ia], b_df["xr"][ib]
        oa, ob = a_df["i_outlier"][ia], b_df["i_outlier"][ib]
        print(f"{yr} | {ca:10.2f} {cb:11.2f} {ca/cb:6.3f} | {rb/ra:12.6f} | {xa:7.4f} {xb:8.4f} | {str(oa):10s} {str(ob)}")

    # 50-year rgdpna ratio (1970-2019)
    rg_ratios = []
    xr_diff_yrs = []
    for yr in range(1950, 2020):
        if ("SDN", yr) in a_idx and ("SDN", yr) in b_idx:
            ia, ib = a_idx[("SDN", yr)], b_idx[("SDN", yr)]
            ra, rb = a_df["rgdpna"][ia], b_df["rgdpna"][ib]
            if ra is not None and rb is not None:
                rg_ratios.append(rb / ra)
            xa, xb = a_df["xr"][ia], b_df["xr"][ib]
            if xa is not None and xb is not None and abs(xb / xa - 1.0) > 0.001:
                xr_diff_yrs.append(yr)
    print(f"\nSDN rgdpna 10.01/10.0: n={len(rg_ratios)}, mean={statistics.mean(rg_ratios):.6f}, sd={statistics.stdev(rg_ratios):.3e}")
    print(f"SDN xr |10.01/10.0 - 1| > 0.1% years ({len(xr_diff_yrs)}): {xr_diff_yrs}")

    # All countries 2017 cgdpe ratio (control)
    all_2017 = []
    for (iso, yr), ia in a_idx.items():
        if yr == 2017 and (iso, yr) in b_idx:
            ca, cb = a_df["cgdpe"][ia], b_df["cgdpe"][b_idx[(iso, yr)]]
            if ca is not None and cb is not None and cb != 0:
                all_2017.append((ca / cb, iso))
    all_2017.sort(reverse=True)
    med = statistics.median(r for r, _ in all_2017)
    print(f"\nAll countries 2017 cgdpe 10.0/10.01: n={len(all_2017)}, median={med:.6f}")
    print("Top 5:", [(iso, round(r, 6)) for r, iso in all_2017[:5]])
    print("Bottom 3:", [(iso, round(r, 6)) for r, iso in all_2017[-3:]])

    # Cross-check World Bank PA.NUS.FCRF (SDN 2008-2019)
    print("\n=== [2] World Bank PA.NUS.FCRF vs PWT 10.0 xr (SDN 2008-2019) ===")
    try:
        req = urllib.request.Request(WB_URL, headers={"User-Agent": "Mozilla/5.0 (OpenSciLangVerifier/1.0)"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            wb_json = json.loads(resp.read().decode("utf-8"))
        wb_map = {int(e["date"]): e["value"] for e in wb_json[1] if e["value"] is not None}
        for yr in range(2008, 2020):
            xa = a_df["xr"][a_idx[("SDN", yr)]]
            xb = b_df["xr"][b_idx[("SDN", yr)]]
            wbv = wb_map.get(yr)
            print(f"{yr}: PWT10.0={xa:7.4f}, WB_FCRF={wbv if wbv is None else f'{wbv:7.4f}'}, PWT10.01={xb:7.4f}")
    except Exception as exc:
        print(f"WB API fetch failed: {type(exc).__name__}: {exc}")

    # Check ratio with cited ICP 2017 rate 20.13
    xr17_a = a_df["xr"][a_idx[("SDN", 2017)]]
    c17_a = a_df["cgdpe"][a_idx[("SDN", 2017)]]
    c17_b = b_df["cgdpe"][b_idx[("SDN", 2017)]]
    print(f"\nCited ICP 2017 rate 20.13 / PWT10.0 xr_2017 ({xr17_a:.4f}) = {20.13/xr17_a:.4f} vs cgdpe ratio {c17_a/c17_b:.4f} (rel diff {abs(20.13/xr17_a - c17_a/c17_b)/(c17_a/c17_b)*100:.3f}%)")

if __name__ == "__main__":
    main()
