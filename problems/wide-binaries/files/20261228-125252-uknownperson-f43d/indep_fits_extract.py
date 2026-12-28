#!/usr/bin/env python3
"""Independent pure-Python + NumPy FITS binary table (.fits.gz) reader for
El-Badry, Rix & Heintz (2021) eDR3 catalog (`all_columns_catalog.fits.gz`).

Requires NO astropy or fitsio. Streams directly from gzip in row chunks and
extracts only the requested columns into a compact .npz file.
"""
import argparse
import gzip
import re
import time
from pathlib import Path

import numpy as np

# FITS TFORM -> (numpy base dtype, byte width)
FITS_TYPES = {
    "L": ("|S1", 1),
    "B": ("u1", 1),
    "I": (">i2", 2),
    "J": (">i4", 4),
    "K": (">i8", 8),
    "E": (">f4", 4),
    "D": (">f8", 8),
    "A": ("|S1", 1),
}


def read_header(fh):
    """Read 2880-byte FITS header blocks until END card. Returns dict of cards."""
    cards = {}
    while True:
        block = fh.read(2880)
        if len(block) < 2880:
            raise EOFError("Unexpected EOF reading FITS header")
        for i in range(0, 2880, 80):
            line = block[i:i + 80].decode("ascii", errors="replace")
            if line[:3] == "END" and line[3:80].strip() == "":
                return cards
            if "=" in line[:9]:
                key = line[:8].strip()
                val_part = line[10:].split("/")[0].strip()
                if val_part.startswith("'") and "'" in val_part[1:]:
                    val = val_part[1:val_part.rindex("'")].strip()
                else:
                    try:
                        val = int(val_part)
                    except ValueError:
                        try:
                            val = float(val_part)
                        except ValueError:
                            val = val_part
                cards[key] = val


def skip_bytes(fh, n):
    """Skip n bytes cleanly (padded to 2880-byte block boundary)."""
    rem = n
    chunk = 16 * 1024 * 1024
    while rem > 0:
        data = fh.read(min(rem, chunk))
        if not data:
            raise EOFError("Unexpected EOF skipping FITS data")
        rem -= len(data)


def parse_bintable_cols(hdr):
    tfields = int(hdr["TFIELDS"])
    cols = {}
    offset = 0
    for i in range(1, tfields + 1):
        name = str(hdr[f"TTYPE{i}"]).strip()
        tform = str(hdr[f"TFORM{i}"]).strip()
        m = re.match(r"^(\d*)([A-Z])$", tform)
        if not m:
            raise ValueError(f"Unsupported TFORM {tform!r} for {name}")
        cnt = int(m.group(1)) if m.group(1) else 1
        code = m.group(2)
        base_dt, bw = FITS_TYPES[code]
        nbytes = cnt * bw
        if code == "A":
            dt = f"|S{cnt}"
        elif cnt == 1:
            dt = base_dt
        else:
            dt = f"({cnt},){base_dt}"
        cols[name] = (offset, dt, nbytes)
        offset += nbytes
    return cols, offset


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fits_gz")
    ap.add_argument("out_npz")
    args = ap.parse_args()

    wanted = [
        "source_id1", "source_id2",
        "parallax1", "parallax2",
        "parallax_error1", "parallax_error2",
        "parallax_over_error1", "parallax_over_error2",
        "phot_g_mean_mag1", "phot_g_mean_mag2",
        "ruwe1", "ruwe2",
        "astrometric_params_solved1", "astrometric_params_solved2",
        "pairdistance", "sep_AU", "R_chance_align",
    ]
    t0 = time.time()
    with gzip.open(args.fits_gz, "rb") as fh:
        # Primary HDU
        h0 = read_header(fh)
        naxis = int(h0.get("NAXIS", 0))
        if naxis > 0:
            bitpix = abs(int(h0["BITPIX"])) // 8
            sz = bitpix
            for k in range(1, naxis + 1):
                sz *= int(h0[f"NAXIS{k}"])
            pad = ((sz + 2879) // 2880) * 2880
            skip_bytes(fh, pad)

        # Extension 1: BINTABLE
        h1 = read_header(fh)
        assert h1.get("XTENSION") == "BINTABLE", f"Expected BINTABLE, got {h1.get('XTENSION')}"
        row_bytes = int(h1["NAXIS1"])
        nrows = int(h1["NAXIS2"])
        cols, parsed_row_bytes = parse_bintable_cols(h1)
        assert parsed_row_bytes == row_bytes, f"Row width mismatch: {parsed_row_bytes} vs {row_bytes}"
        print(f"BINTABLE: {nrows:,} rows, {h1['TFIELDS']} cols, {row_bytes} bytes/row", flush=True)

        missing = [c for c in wanted if c not in cols]
        if missing:
            raise KeyError(f"Missing columns: {missing}")

        # Build numpy structured dtype only for wanted columns (with byte offsets!)
        names, formats, offsets = [], [], []
        for c in wanted:
            off, dt, _ = cols[c]
            names.append(c)
            formats.append(dt)
            offsets.append(off)
        sub_dtype = np.dtype({"names": names, "formats": formats, "offsets": offsets, "itemsize": row_bytes})

        out = {}
        for c in wanted:
            _, dt, _ = cols[c]
            native_dt = np.dtype(dt).newbyteorder("=")
            out[c] = np.empty(nrows, dtype=native_dt)

        chunk_rows = 50000
        pos = 0
        while pos < nrows:
            n = min(chunk_rows, nrows - pos)
            raw = fh.read(n * row_bytes)
            if len(raw) != n * row_bytes:
                raise EOFError(f"Short read at row {pos}: got {len(raw)} vs {n * row_bytes}")
            arr = np.frombuffer(raw, dtype=sub_dtype, count=n)
            for c in wanted:
                out[c][pos:pos + n] = arr[c]
            pos += n
            if pos % 250000 == 0 or pos == nrows:
                print(f"  read {pos:,} / {nrows:,} ({time.time()-t0:.1f}s)", flush=True)

    np.savez(args.out_npz, **out)
    print(f"Saved {args.out_npz} ({Path(args.out_npz).stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
