#!/usr/bin/env python3
"""Independent verification of legacy-27edd2d2ba7e (bns-disk-eq-3, arXiv:2511.08784v1).

Live-fetches:
  - arXiv:2511.08784v1 e-print source (Table 1, Eq. 3, Section 2/3 wording)
  - Zenodo 4283517 (Nedora et al. 2021 summary_table.csv, checking SHA-256)
And verifies exact calculus of Eq. (3), negative predictions and rising-branch counts
on the 119 non-NaN Nedora rows, abs(Eq. 3) reproduction of Table 1 row 1,
reconstructed Radice+Kiuchi 56/63 split, 175 double-counted intermediate regime,
and Table 1 BIC complexity consistency. Single-threaded, pure Python stdlib.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import tarfile
import urllib.request

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def fetch(url: str, timeout: int = 45) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def eq3(c1: float) -> float:
    return 0.118824 - 0.142985 * math.sin(math.sin(40.896317 * c1))


def deq3(c1: float) -> float:
    w = 40.896317
    return -0.142985 * w * math.cos(math.sin(w * c1)) * math.cos(w * c1)


def metrics(ys: list[float], ps: list[float], k_bic: int | None = None):
    n = len(ys)
    ybar = sum(ys) / n
    ss_res = sum((y - p) ** 2 for y, p in zip(ys, ps))
    ss_tot = sum((y - ybar) ** 2 for y in ys)
    mse = ss_res / n
    mae = sum(abs(y - p) for y, p in zip(ys, ps)) / n
    r2 = 1.0 - ss_res / ss_tot
    bic = n * math.log(mse) + k_bic * math.log(n) if k_bic is not None else None
    return mse, mae, r2, bic


def main() -> None:
    print("=== 1. EXACT CALCULUS OF EQ. (3) ===")
    a, b, w = 0.118824, 0.142985, 40.896317
    period = 2.0 * math.pi / w
    dec_lo, dec_hi = 1.5 * math.pi / w, 2.5 * math.pi / w
    s_root = math.asin(a / b)
    t_root = math.asin(s_root)
    z0_l, z0_r = t_root / w, (math.pi - t_root) / w
    z1_l, z1_r = (2.0 * math.pi + t_root) / w, (3.0 * math.pi - t_root) / w
    c_min = 2.5 * math.pi / w
    print(f"  period = {period:.10f}")
    print(f"  decreasing half-period = [{dec_lo:.10f}, {dec_hi:.10f}] (width {dec_hi-dec_lo:.10f})")
    print(f"  k=0 neg window = ({z0_l:.10f}, {z0_r:.10f})")
    print(f"  k=1 neg window = ({z1_l:.10f}, {z1_r:.10f}), width = {z1_r-z1_l:.10f}")
    print(f"  global min at C1 = {c_min:.10f}: M_disk = {eq3(c_min):+.6f} M_sun (dM/dC1={deq3(c_min):+.3e})")

    print("\n=== 2. ARXIV:2511.08784v1 E-PRINT CHECK ===")
    raw_arx = fetch("https://arxiv.org/e-print/2511.08784v1")
    tf = tarfile.open(fileobj=io.BytesIO(raw_arx), mode="r:*")
    tex_names = [m.name for m in tf.getmembers() if m.name.endswith(".tex")]
    tex = "".join(tf.extractfile(n).read().decode("utf-8", errors="ignore") for n in tex_names)
    print(f"  tex files: {tex_names}, chars={len(tex):,}")
    for tok in ["0.118824", "0.142985", "40.896317", "0.002697", "0.035435", "0.611964", "660.945373", "524.063305", "637.580875", "56", "63"]:
        print(f"  token {tok!r:14s}: count={tex.count(tok)}")

    print("\n=== 3. LIVE ZENODO 4283517 summary_table.csv ===")
    meta = json.loads(fetch("https://zenodo.org/api/records/4283517").decode("utf-8"))
    csv_entry = next(f for f in meta["files"] if f["key"] == "summary_table.csv")
    csv_b = fetch(csv_entry["links"]["self"])
    print(f"  summary_table.csv: {len(csv_b):,} B, sha256={hashlib.sha256(csv_b).hexdigest()}")
    rows = list(csv.DictReader(io.StringIO(csv_b.decode("utf-8"))))
    print(f"  total CSV rows={len(rows)}, sample cols={list(rows[0].keys())[:15]}")
    # Filter non-NaN Mdisk and inspect bibkey/source columns
    m_col = next(k for k in rows[0].keys() if "Mdisk" in k or "mdisk" in k.lower())
    c1_col = next(k for k in rows[0].keys() if k in ("C1", "C_1", "comp1") or "C1" in k or "compact" in k.lower())
    ref_col = next((k for k in rows[0].keys() if "bib" in k.lower() or "ref" in k.lower() or "source" in k.lower()), None)
    print(f"  detected cols: Mdisk={m_col}, C1={c1_col}, ref={ref_col}")
    valid = []
    for r in rows:
        try:
            md = float(r[m_col])
            m1 = float(r["M1"])
            m2 = float(r["M2"])
            c1 = float(r["C2"]) if m2 <= m1 else float(r["C1"])
        except (ValueError, TypeError):
            continue
        if math.isnan(md) or math.isnan(c1):
            continue
        valid.append((r, c1, md))
    print(f"  valid non-NaN rows = {len(valid)}")
    ys = [md for _, _, md in valid]
    c1s = [c1 for _, c1, _ in valid]
    ps_raw = [eq3(c) for c in c1s]
    ps_abs = [abs(eq3(c)) for c in c1s]
    neg_cnt = sum(p < 0.0 for p in ps_raw)
    rise_cnt = sum(deq3(c) > 0.0 for c in c1s)
    mse_r, mae_r, r2_r, bic_r = metrics(ys, ps_raw, 9)
    mse_a, mae_a, r2_a, bic_a = metrics(ys, ps_abs, 9)
    print(f"  Raw Eq.(3) on {len(valid)}: MSE={mse_r:.6f}, MAE={mae_r:.6f}, R2={r2_r:.6f}, BIC(k=9)={bic_r:.6f}, neg={neg_cnt}, rising={rise_cnt}")
    print(f"  abs(Eq.3)  on {len(valid)}: MSE={mse_a:.6f}, MAE={mae_a:.6f}, R2={r2_a:.6f}, BIC(k=9)={bic_a:.6f}")

    # Group counts by ref_col to identify Radice+18 / Kiuchi+19
    if ref_col:
        from collections import Counter
        cnt = Counter(r[ref_col] for r, _, _ in valid)
        print(f"  ref counts: {cnt.most_common(15)}")
        in56 = [(r, c1, md) for r, c1, md in valid if "radice" in r[ref_col].lower() or "kiuchi" in r[ref_col].lower()]
        out63 = [(r, c1, md) for r, c1, md in valid if not ("radice" in r[ref_col].lower() or "kiuchi" in r[ref_col].lower())]
        print(f"  split (Radice/Kiuchi vs other): in={len(in56)}, out={len(out63)}")
        if in56 and out63:
            mi = metrics([x[2] for x in in56], [eq3(x[1]) for x in in56], 9)
            mo = metrics([x[2] for x in out63], [eq3(x[1]) for x in out63], 9)
            print(f"    in  ({len(in56)}): MSE={mi[0]:.6f}, MAE={mi[1]:.6f}, R2={mi[2]:.4f}")
            print(f"    out ({len(out63)}): MSE={mo[0]:.6f}, MAE={mo[1]:.6f}, R2={mo[2]:.4f}")
            # Double-counted Nedora21 + in56 on 0.05 < M_disk < 0.20
            pool175 = [(r, c1, md) for r, c1, md in (valid + in56) if 0.05 < md < 0.20]
            m175 = metrics([x[2] for x in pool175], [eq3(x[1]) for x in pool175])
            print(f"    pool175 (0.05<M<0.20, n={len(pool175)}): PyOp MSE={m175[0]:.4e}")

    print("\n=== 4. TABLE 1 BIC DECOMPOSITION ===")
    ll_gap = 119.0 * math.log((1.0 - 0.611964) / (1.0 - 0.581383))
    comp_pen = (9 - 12) * math.log(119.0)
    print(f"  PyOperon - Lund25 BIC = {-660.945373 - (-637.580875):.4f}, LL_R2={ll_gap:.4f} + Comp={comp_pen:.4f} = {ll_gap+comp_pen:.4f}")
    k_rad = (-524.063305 - 119.0 * math.log(0.006179)) / math.log(119.0)
    print(f"  Radice18 implied k = {k_rad:.3f} (printed 12, diff ~5 => {5*math.log(119):.4f})")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
