"""Independent verification script for OpenSciLang record 20261227-114125-gavinnull-1d2c.

Parses RDX3 (.rda) files directly using Python stdlib only (no R, no pyreadr, no third-party deps).

Usage:
    python verify_1d2c.py <dir-with-tarballs>

Expects:
    pwt10_10.0-0.tar.gz   (CRAN Archive)
    pwt10_10.01-0.tar.gz  (CRAN current)
"""
import hashlib
import lzma
import math
import statistics
import struct
import sys
import tarfile
from pathlib import Path

# R SEXPTYPE constants
SYMSXP = 1
LISTSXP = 2
CHARSXP = 9
LGLSXP = 10
INTSXP = 13
REALSXP = 14
STRSXP = 16
VECSXP = 19
ALTREP_SXP = 238
REFSXP = 255
NILVALUE_SXP = 254
BASEENV_SXP = 253
EMPTYENV_SXP = 252
GLOBALENV_SXP = 251
UNBOUNDVALUE_SXP = 250
MISSINGARG_SXP = 249
HAS_OBJECT = 1 << 8
HAS_ATTR = 1 << 9
HAS_TAG = 1 << 10
IS_NA_INT = -2147483648


class RDX3Reader:
    def __init__(self, buf: bytes):
        self.buf = buf
        self.pos = 0
        self.refs = []  # 1-indexed in RDX

    def read_bytes(self, n: int) -> bytes:
        out = self.buf[self.pos : self.pos + n]
        if len(out) != n:
            raise EOFError(f"Expected {n} bytes at {self.pos}, got {len(out)}")
        self.pos += n
        return out

    def read_int(self) -> int:
        return struct.unpack(">i", self.read_bytes(4))[0]

    def read_uint(self) -> int:
        return struct.unpack(">I", self.read_bytes(4))[0]

    def read_length(self) -> int:
        n = self.read_int()
        if n == -1:
            hi, lo = struct.unpack(">II", self.read_bytes(8))
            return (hi << 32) | lo
        return n

    def parse_header(self):
        magic = self.read_bytes(5)
        if magic not in (b"RDX3\n", b"RDX2\n"):
            raise ValueError(f"Unsupported magic: {magic!r}")
        fmt = self.read_bytes(2)
        if fmt != b"X\n":
            raise ValueError(f"Unsupported format: {fmt!r}")
        ver = self.read_int()
        wver = self.read_int()
        rver = self.read_int()
        if magic == b"RDX3\n":
            enc_len = self.read_int()
            enc = self.read_bytes(enc_len)
        else:
            enc = b""
        return magic, ver, wver, rver, enc

    def read_item(self):
        flags = self.read_uint()
        typ = flags & 0xFF
        has_attr = bool(flags & HAS_ATTR)
        has_tag = bool(flags & HAS_TAG)

        if typ == NILVALUE_SXP:
            return None
        if typ in (BASEENV_SXP, EMPTYENV_SXP, GLOBALENV_SXP, UNBOUNDVALUE_SXP, MISSINGARG_SXP):
            return None
        if typ == REFSXP:
            idx = flags >> 8
            if idx == 0:
                idx = self.read_int()
            return self.refs[idx - 1]
        if typ == SYMSXP:
            name = self.read_item()
            self.refs.append(name)
            return name
        if typ == CHARSXP:
            n = self.read_length()
            if n == -1:
                return None
            raw = self.read_bytes(n)
            return raw.decode("utf-8", errors="replace")
        if typ == LISTSXP:
            attr = self.read_item() if has_attr else None
            tag = self.read_item() if has_tag else None
            car = self.read_item()
            cdr = self.read_item()
            items = [(tag, car)]
            if isinstance(cdr, list):
                items.extend(cdr)
            return items
        if typ == ALTREP_SXP:
            info = self.read_item()
            state = self.read_item()
            attr = self.read_item()
            ad = dict(attr) if isinstance(attr, list) else {}
            if (
                isinstance(info, list)
                and info
                and info[0][1] == "wrap_integer"
                and isinstance(state, list)
                and state
                and isinstance(state[0][1], tuple)
            ):
                vals = state[0][1][0]
                if "levels" in ad:
                    lv = ad["levels"]
                    lv_list = lv[0] if isinstance(lv, tuple) else lv
                    vals = [None if v is None else lv_list[v - 1] for v in vals]
                return (vals, ad)
            return ("ALTREP", info, state, attr)
        if typ == LGLSXP:
            n = self.read_length()
            arr = list(struct.unpack(f">{n}i", self.read_bytes(4 * n)))
            vals = [None if x == IS_NA_INT else bool(x) for x in arr]
            attr = self.read_item() if has_attr else None
            return (vals, dict(attr) if isinstance(attr, list) else {})
        if typ == INTSXP:
            n = self.read_length()
            arr = list(struct.unpack(f">{n}i", self.read_bytes(4 * n)))
            vals = [None if x == IS_NA_INT else x for x in arr]
            attr = self.read_item() if has_attr else None
            ad = dict(attr) if isinstance(attr, list) else {}
            if "levels" in ad:
                lv = ad["levels"]
                lv_list = lv[0] if isinstance(lv, tuple) else lv
                vals = [None if v is None else lv_list[v - 1] for v in vals]
            return (vals, ad)
        if typ == REALSXP:
            n = self.read_length()
            arr = list(struct.unpack(f">{n}d", self.read_bytes(8 * n)))
            # R NA_real_ is a specific NaN payload; IEEE NaN check covers both NA and NaN
            vals = [None if math.isnan(x) else x for x in arr]
            attr = self.read_item() if has_attr else None
            return (vals, dict(attr) if isinstance(attr, list) else {})
        if typ == STRSXP:
            n = self.read_length()
            vals = [self.read_item() for _ in range(n)]
            attr = self.read_item() if has_attr else None
            return (vals, dict(attr) if isinstance(attr, list) else {})
        if typ == VECSXP:
            n = self.read_length()
            vals = [self.read_item() for _ in range(n)]
            attr = self.read_item() if has_attr else None
            return (vals, dict(attr) if isinstance(attr, list) else {})
        raise ValueError(f"Unsupported SEXPTYPE {typ} (flags={flags:#x}) at pos={self.pos}")


def load_rda_df(tar_path: Path, member: str):
    with tarfile.open(tar_path, "r:gz") as tf:
        raw = tf.extractfile(member).read()
    sha = hashlib.sha256(raw).hexdigest()
    dec = lzma.decompress(raw)
    rdr = RDX3Reader(dec)
    rdr.parse_header()
    obj = rdr.read_item()
    # Top-level pairlist: [(symbol_name, dataframe)]
    name, (cols, attrs) = obj[0]
    colnames = attrs["names"][0]
    df = {cn: cols[i][0] for i, cn in enumerate(colnames)}
    nrows = len(next(iter(df.values())))
    return name, df, nrows, len(colnames), len(raw), sha


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python verify_1d2c.py <dir-with-tarballs>")
    d = Path(sys.argv[1])
    t100 = d / "pwt10_10.0-0.tar.gz"
    t101 = d / "pwt10_10.01-0.tar.gz"

    print("=== Tarballs & .rda SHA-256 ===")
    for p in (t100, t101):
        print(f"  {p.name}: size={p.stat().st_size} sha256={hashlib.sha256(p.read_bytes()).hexdigest()}")

    n0, df0, nr0, nc0, sz0, sh0 = load_rda_df(t100, "pwt10/data/pwt10.0.rda")
    n0b, df0b, nr0b, nc0b, sz0b, sh0b = load_rda_df(t101, "pwt10/data/pwt10.0.rda")
    n1, df1, nr1, nc1, sz1, sh1 = load_rda_df(t101, "pwt10/data/pwt10.01.rda")
    print(f"  10.0-0/pwt10.0.rda: name={n0} shape={nr0}x{nc0} size={sz0} sha256={sh0}")
    print(f"  10.01-0/pwt10.0.rda: name={n0b} shape={nr0b}x{nc0b} size={sz0b} sha256={sh0b} (identical={sh0==sh0b})")
    print(f"  10.01-0/pwt10.01.rda: name={n1} shape={nr1}x{nc1} size={sz1} sha256={sh1}")

    def index_df(df):
        cc_col = "countrycode" if "countrycode" in df else "isocode"
        out = {}
        n = len(df[cc_col])
        for i in range(n):
            out[(df[cc_col][i], df["year"][i])] = i
        return out

    idx0 = index_df(df0)
    idx1 = index_df(df1)

    print("\n=== Sudan 2008-2019 (10.0 vs 10.01) ===")
    vars_num = ("cgdpe", "cgdpo", "rgdpe", "rgdpna", "xr", "pl_gdpo")
    for yr in range(2008, 2020):
        i0 = idx0[("SDN", yr)]
        i1 = idx1[("SDN", yr)]
        parts = [f"{yr}:"]
        for v in vars_num:
            v0, v1 = df0[v][i0], df1[v][i1]
            rat = v0 / v1 if (v0 is not None and v1 is not None and v1 != 0) else float("nan")
            parts.append(f"{v}={v0:.5g}/{v1:.5g}({rat:.4f})")
        parts.append(f"i_outlier={df0['i_outlier'][i0]}/{df1['i_outlier'][i1]}")
        print("  " + " ".join(parts))

    print("\n=== Exact 2017 Sudan values ===")
    i0, i1 = idx0[("SDN", 2017)], idx1[("SDN", 2017)]
    for v in vars_num:
        v0, v1 = df0[v][i0], df1[v][i1]
        print(f"  {v:8s}: 10.0={v0!r}  10.01={v1!r}  10.0/10.01={v0/v1:.6f}")
    print(f"  i_outlier: 10.0={df0['i_outlier'][i0]}  10.01={df1['i_outlier'][i1]}")

    print("\n=== Sudan rgdpna ratio (10.01 / 10.0) across all common years ===")
    rr = []
    xr_diff_yrs = []
    for yr in range(1950, 2020):
        if ("SDN", yr) in idx0 and ("SDN", yr) in idx1:
            j0, j1 = idx0[("SDN", yr)], idx1[("SDN", yr)]
            a, b = df0["rgdpna"][j0], df1["rgdpna"][j1]
            if a is not None and b is not None:
                rr.append((yr, b / a))
            x0, x1 = df0["xr"][j0], df1["xr"][j1]
            if x0 is not None and x1 is not None and abs(x0 - x1) / max(abs(x0), abs(x1)) > 0.001:
                xr_diff_yrs.append(yr)
    vals = [x[1] for x in rr]
    print(f"  n={len(rr)} years={rr[0][0]}-{rr[-1][0]} mean={statistics.mean(vals):.9f} sd={statistics.stdev(vals):.3e} inv_mean={1/statistics.mean(vals):.6f}")
    # Group contiguous xr_diff_yrs
    ranges = []
    for y in xr_diff_yrs:
        if not ranges or y != ranges[-1][1] + 1:
            ranges.append([y, y])
        else:
            ranges[-1][1] = y
    print(f"  xr diff > 0.1% years ({len(xr_diff_yrs)}): {ranges}")

    print("\n=== All-country 2017 cgdpe ratio (10.0 / 10.01) ===")
    ratios = []
    for (cc, yr), j0 in idx0.items():
        if yr == 2017 and (cc, yr) in idx1:
            j1 = idx1[(cc, yr)]
            v0, v1 = df0["cgdpe"][j0], df1["cgdpe"][j1]
            if v0 is not None and v1 is not None and v1 != 0:
                ratios.append((cc, v0 / v1, abs(math.log(v0 / v1))))
    ratios.sort(key=lambda x: x[2], reverse=True)
    med = statistics.median([x[1] for x in ratios])
    print(f"  n={len(ratios)} median={med:.5f}")
    for th in (0.01, 0.05, 0.10, 0.50):
        cnt = sum(1 for _, r, _ in ratios if abs(r - 1.0) > th)
        print(f"  |r-1| > {th:.0%}: {cnt}")
    print("  Top 6 by |ln(r)|:", [(cc, round(r, 6)) for cc, r, _ in ratios[:6]])
    non_sdn = [x for x in ratios if x[0] != "SDN"]
    max_ns = max(non_sdn, key=lambda x: x[1])
    min_ns = min(non_sdn, key=lambda x: x[1])
    print(f"  excl SDN max={max_ns[0]}:{max_ns[1]:.6f}, min={min_ns[0]}:{min_ns[1]:.6f}")
    non_sc = [x for x in ratios if x[0] not in ("SDN", "CHN")]
    max_dev = max(non_sc, key=lambda x: abs(x[1] - 1.0))
    print(f"  excl SDN,CHN max |r-1|={max_dev[0]}:{max_dev[1]:.6f} ({abs(max_dev[1]-1)*100:.4f}%)")


if __name__ == "__main__":
    main()
