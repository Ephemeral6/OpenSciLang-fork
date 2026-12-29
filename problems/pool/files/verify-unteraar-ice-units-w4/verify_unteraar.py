"""Independent pure-stdlib verification of pool/unteraar-ice-units.
Bauder (2001) Table A.1 (pp. 155-156, PDF pp. 157-158, printed unit [cm Eis])
was visually transcribed from high-resolution rendered PDF pages without pdftotext.
GLAMOS archives r2020-r2026 are read from the supplied directory after SHA-256 checks.
"""
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
from statistics import mean, median
import sys
from zipfile import ZipFile

DATA = Path(sys.argv[1])
EXPECTED_ZIP = {
    2020: "6bc59c83b465b26d8743052af45b220e71e4d020b7a47f0c1650b7d6db9a0e2e",
    2021: "8c7d271b812a3d25c411a214e0a9b441801cedfb2fc3ae09820bd62879adfeeb",
    2022: "076f65895fb92eb3e70723d6fd525c34922504994f89f8cc9aae6342e6a9d3da",
    2023: "863506bad327a937b34fad676387ffce85d3cdbd214769225f65a37e2cb93735",
    2024: "2bcc46117fd534d46781023ac19f1abdcfb1efc6d3e46465e927a82be81d7782",
    2025: "59c59b56728a69c54179552d8807688af28a959d1986253961cb5b45e26c25f2",
    2026: "daa450162a6324301e852651869eb96277ac8e810b4d4ddbec4124a69d0bac11",
}

# (stake, end_year): (ice_cm, spread_cm, start_MMDD, end_MMDD)
TABLE_A1 = {
    ("090", 1998): (-415, 5, "1024", "0904"),
    ("099", 1997): (-305, 5, "0805", "0708"),
    ("100", 1997): (-633, 5, "1001", "1019"), ("100", 1998): (-722, 5, "1019", "0904"), ("100", 1999): (-605, 5, "0904", "0911"),
    ("101", 1997): (-649, 5, "1001", "1019"), ("101", 1998): (-667, 5, "1019", "0904"),
    ("102", 1997): (-692, 10, "1001", "1019"), ("102", 1998): (-620, 5, "1019", "0904"),
    ("103", 1997): (-417, 5, "1001", "1019"), ("103", 1998): (-356, 5, "1019", "0904"),
    ("104", 1997): (-328, 5, "1001", "1019"), ("104", 1998): (-264, 5, "1019", "0904"), ("104", 1999): (-243, 5, "0904", "0910"),
    ("105", 1997): (-576, 5, "1001", "1019"), ("105", 1998): (-334, 15, "1019", "0904"),
    ("106", 1997): (-634, 5, "1001", "1019"), ("106", 1998): (-565, 10, "1019", "0904"),
    ("107", 1997): (-540, 10, "1001", "1019"), ("107", 1998): (-448, 5, "1019", "0904"),
    ("108", 1997): (-453, 5, "1001", "1019"),
    ("109", 1997): (-420, 5, "1001", "1019"), ("109", 1998): (-406, 5, "1019", "0904"),
    ("110", 1997): (-419, 5, "1001", "1019"), ("110", 1998): (-311, 5, "1019", "0904"), ("110", 1999): (-107, 5, "0904", "0814"),
    ("211", 1997): (-583, 25, "0929", "1020"), ("211", 1998): (-562, 5, "1020", "0904"), ("211", 1999): (-505, 5, "0904", "0910"),
    ("212", 1997): (-543, 15, "0929", "1020"), ("212", 1998): (-650, 5, "1020", "0904"), ("212", 1999): (-366, 5, "0904", "0910"),
    ("213", 1997): (-534, 15, "0929", "1020"), ("213", 1998): (-616, 5, "1020", "0904"), ("213", 1999): (-400, 5, "0904", "0910"),
    ("214", 1997): (-514, 10, "0929", "1020"), ("214", 1998): (-561, 5, "1020", "0904"), ("214", 1999): (-399, 5, "0904", "0910"),
    ("215", 1997): (-491, 5, "0929", "1020"), ("215", 1998): (-485, 5, "1020", "0904"), ("215", 1999): (-408, 15, "0904", "0910"),
    ("216", 1997): (-479, 5, "0929", "1020"), ("216", 1998): (-477, 5, "1020", "0904"), ("216", 1999): (-410, 5, "0904", "0910"),
    ("217", 1997): (-453, 15, "0929", "1020"), ("217", 1998): (-460, 5, "1020", "0904"), ("217", 1999): (-346, 5, "0904", "0910"),
    ("218", 1997): (-238, 5, "0929", "1020"), ("218", 1998): (-255, 5, "1020", "0904"), ("218", 1999): (-434, 5, "0904", "0910"),
    ("220", 1997): (-340, 5, "0929", "1027"), ("220", 1998): (-365, 15, "1020", "0904"),
    ("221", 1997): (-291, 5, "0929", "1020"), ("221", 1998): (-252, 15, "1020", "0904"), ("221", 1999): (-185, 5, "0904", "0910"),
    ("222", 1997): (-399, 5, "0929", "1020"), ("222", 1998): (-573, 5, "1020", "0904"), ("222", 1999): (-354, 5, "0904", "0910"),
    ("223", 1997): (-382, 5, "0929", "1027"), ("223", 1998): (-439, 5, "1020", "0904"), ("223", 1999): (-416, 5, "0904", "0910"),
    ("224", 1997): (-407, 5, "0929", "1027"), ("224", 1998): (-569, 5, "1020", "0904"), ("224", 1999): (-399, 5, "0904", "0910"),
    ("225", 1997): (-405, 5, "0929", "1027"), ("225", 1998): (-412, 5, "1020", "0904"), ("225", 1999): (-333, 5, "0904", "0910"),
    ("226", 1997): (-435, 5, "0929", "1027"), ("226", 1998): (-482, 5, "1020", "0904"), ("226", 1999): (-326, 20, "0904", "0910"),
    ("227", 1997): (-390, 5, "0929", "1027"), ("227", 1998): (-432, 5, "1020", "0904"), ("227", 1999): (-270, 20, "0904", "0910"),
    ("228", 1997): (-245, 5, "0929", "1027"), ("228", 1998): (-227, 5, "1020", "0904"), ("228", 1999): (-206, 5, "0904", "0910"),
    ("229", 1997): (-66, 5, "0929", "1020"), ("229", 1998): (-74, 5, "1020", "0904"), ("229", 1999): (-88, 10, "0904", "0910"),
    ("230", 1997): (-377, 5, "0929", "1027"), ("230", 1998): (-421, 5, "1020", "0904"), ("230", 1999): (-458, 10, "0904", "0910"),
    ("311", 1998): (-380, 5, "1027", "0904"), ("311", 1999): (-89, 5, "0904", "0910"),
    ("312", 1997): (-307, 5, "0929", "1027"), ("312", 1998): (-352, 5, "1027", "0904"), ("312", 1999): (-195, 5, "0904", "0910"),
    ("313", 1997): (-401, 10, "0929", "1027"), ("313", 1998): (-364, 5, "1027", "0904"), ("313", 1999): (-190, 5, "0904", "0910"),
    ("314", 1997): (-340, 5, "0929", "1027"), ("314", 1998): (-389, 5, "1027", "0904"), ("314", 1999): (-135, 15, "0904", "0910"),
    ("321", 1997): (-278, 5, "0929", "1026"), ("321", 1998): (-450, 50, "1026", "0715"),
    ("322", 1997): (-336, 5, "0929", "1026"), ("322", 1998): (-500, 25, "1026", "0805"),
    ("323", 1997): (-381, 5, "0929", "1026"), ("323", 1998): (-500, 25, "1026", "0805"),
    ("324", 1997): (-412, 5, "0929", "1026"), ("324", 1998): (-359, 5, "1026", "0904"),
    ("325", 1997): (-287, 5, "0929", "1026"), ("325", 1998): (-279, 5, "1026", "0904"), ("325", 1999): (-289, 15, "0618", "0910"),
    ("421", 1997): (-286, 5, "0929", "1026"), ("421", 1998): (-369, 25, "1026", "0904"), ("421", 1999): (-88, 20, "0806", "0910"),
    ("422", 1997): (-317, 5, "0929", "1026"), ("422", 1998): (-396, 25, "1026", "0805"),
    ("423", 1997): (-317, 5, "0929", "1026"),
    ("424", 1997): (-326, 5, "0929", "1026"), ("424", 1998): (-403, 25, "1026", "0805"),
    ("606", 1999): (-615, 20, "1108", "0910"),
    ("610", 1999): (-213, 10, "0618", "0910"),
    ("700", 1999): (-270, 15, "0904", "0908"),
    ("702", 1999): (-247, 15, "0904", "0911"),
    ("703", 1999): (-210, 15, "0904", "0910"),
    ("704", 1999): (-205, 15, "0904", "0910"),
    ("705", 1999): (-170, 5, "1108", "0910"),
    ("706", 1999): (-188, 5, "1108", "0910"),
    ("707", 1999): (-195, 5, "1108", "0910"),
    ("708", 1999): (-228, 5, "1108", "0910"),
    ("709", 1999): (-152, 5, "0618", "0910"),
    ("710", 1999): (-240, 5, "0528", "0910"),
    ("804", 1999): (-367, 10, "0617", "0910"),
    ("805", 1999): (-110, 15, "0617", "0910"),
    ("806", 1999): (-22, 10, "0617", "0910"),
    ("902", 1999): (-417, 5, "0625", "0702"),
    ("GPSB", 1999): (-563, 25, "0904", "0911"),
    ("GPSC", 1999): (-471, 10, "0619", "0910"),
    ("GPSZ", 1999): (-473, 5, "0618", "0910"),
}

assert len(TABLE_A1) == 131
assert Counter(y for _, y in TABLE_A1) == {1997: 43, 1998: 42, 1999: 46}

def trunc0(num, den):
    # truncate rational num/den toward zero (den > 0)
    return int(num / den) if num >= 0 else -int((-num) / den)

def pred_pair(yr, B):
    H = trunc0(100 * B, 9)
    if yr in (2020, 2021):
        return (H, 10 * B)
    elif yr in (2022, 2023):
        return (H, 9 * H)
    else:
        return (trunc0(H, 10), trunc0(9 * H, 10))

def load_ua(yr):
    p = DATA / f"glamos_r{yr}.zip"
    raw = p.read_bytes()
    assert sha256(raw).hexdigest() == EXPECTED_ZIP[yr], f"SHA mismatch r{yr}"
    with ZipFile(p) as zf:
        nm = [n for n in zf.namelist() if n.endswith("annual/unteraar_annual.dat")][0]
        lines = zf.read(nm).decode("utf-8", errors="replace").splitlines()
        stamp = lines[3].strip()
        rows = {}
        for ln in lines:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            ps = s.split()
            key = (ps[0], int(ps[3][:4]))
            rows[key] = {
                "d0": ps[1], "d1": ps[3], "days": float(ps[5]),
                "raw": int(ps[11]), "rho": int(ps[12]), "dq": int(ps[13]),
                "we": int(ps[14]), "mq": int(ps[15]), "mt": int(ps[16]),
                "err": int(ps[17]), "rerr": int(ps[18]), "derr": int(ps[19]),
            }
        # control glaciers
        ctrl = {}
        for n in zf.namelist():
            if not ("annual/" in n and n.endswith("_annual.dat")) or n.endswith("unteraar_annual.dat"):
                continue
            for ln in zf.read(n).decode("utf-8", errors="replace").splitlines():
                s = ln.strip()
                if not s or s.startswith("#"):
                    continue
                ps = s.split()
                if len(ps) < 20:
                    continue
                try:
                    y_end = int(ps[3][:4])
                    if 1997 <= y_end <= 1999 and int(ps[14]) < 0 and int(ps[12]) == 900 and ps[6] == "1" and ps[13] == "1" and ps[15] == "1" and ps[16] == "1":
                        ck = (n.split("/")[-1], ps[0], ps[1], ps[3], ps[7], ps[8])
                        ctrl[ck] = abs(9 * int(ps[11]) - int(ps[14]))
                except ValueError:
                    pass
    return stamp, rows, ctrl

all_ua = {}
for yr in sorted(EXPECTED_ZIP):
    st, rows, ctrl = load_ua(yr)
    all_ua[yr] = rows
    assert len(rows) == 109
    assert set(rows) <= set(TABLE_A1)
    strict = [k for k, r in rows.items() if (r["d0"][4:], r["d1"][4:]) == (TABLE_A1[k][2], TABLE_A1[k][3])]
    assert len(strict) == 98
    pair_ok = sum(1 for k, r in rows.items() if (r["raw"], r["we"]) == pred_pair(yr, TABLE_A1[k][0]))
    p_pct = 20 if yr in (2020, 2021) else 15
    den = 100 if yr in (2020, 2021) else 1000
    e_ok = sum(1 for r in rows.values() if isqrt((45 * den)**2 + (p_pct * abs(r["we"]))**2) // den == r["err"])
    if yr in (2020, 2021):
        d_ok = sum(1 for r in rows.values() if (p_pct * abs(r["we"])) // den == r["derr"])
    else:
        d_ok = sum(1 for r in rows.values() if (p_pct * abs(r["we"]) - 1) // den == r["derr"])
    mean_98 = mean(rows[k]["we"] for k in strict)
    mean_err = mean(r["err"] for r in rows.values())
    max_9r_w = max(abs(9 * r["raw"] - r["we"]) for r in rows.values())
    r100 = rows[("100", 1998)]
    print(f"r{yr} [{st[24:48].strip()}] 100/98=(R={r100['raw']}, W={r100['we']}, D={r100['derr']}, E={r100['err']}) "
          f"mean98={mean_98:.2f} meanE={mean_err:.2f} max|9R-W|={max_9r_w} "
          f"pair/E/D={pair_ok}/{e_ok}/{d_ok} ctrl={len(ctrl)} max_ctrl={max(ctrl.values()) if ctrl else -1}")

# Physical comparison on 98 strict matched-date rows
strict98 = [k for k, r in all_ua[2024].items() if (r["d0"][4:], r["d1"][4:]) == (TABLE_A1[k][2], TABLE_A1[k][3])]
b98_mean = mean(9 * TABLE_A1[k][0] for k in strict98)
w24_mean = mean(all_ua[2024][k]["we"] for k in strict98)
diff_mean = w24_mean - b98_mean
ratio_pct = (w24_mean / b98_mean - 1.0) * 100.0
print(f"\n98 strict mean 9B={b98_mean:.2f}, r2024-26 mean W={w24_mean:.2f}, diff={diff_mean:.2f} mm w.e., ratio=+{ratio_pct:.2f}%")
print("r2024 W==10B:", sum(1 for k in strict98 if all_ua[2024][k]["we"] == 10 * TABLE_A1[k][0]),
      "W==10B+1:", sum(1 for k in strict98 if all_ua[2024][k]["we"] == 10 * TABLE_A1[k][0] + 1))
diffs = [all_ua[2024][k]["we"] - 9 * TABLE_A1[k][0] for k in strict98]
print(f"W - 9B range: [{min(diffs)}, {max(diffs)}] mm w.e.")
print("min |W - 9.17*B|:", f"{min(abs(all_ua[2024][k]['we'] - 9.17 * TABLE_A1[k][0]) for k in strict98):.2f}")
print("within 9u+1:", sum(1 for k in strict98 if abs(all_ua[2024][k]["we"] - 9 * TABLE_A1[k][0]) <= 9 * TABLE_A1[k][1] + 1),
      "within 9u+1+E:", sum(1 for k in strict98 if abs(all_ua[2024][k]["we"] - 9 * TABLE_A1[k][0]) <= 9 * TABLE_A1[k][1] + 1 + all_ua[2024][k]["err"]))

# r2021 intermediate check (18 matches)
with ZipFile(DATA / "glamos_r2021.zip") as zf:
    inm = [n for n in zf.namelist() if n.endswith("intermediate/unteraar_intermediate.dat")][0]
    i_ok = 0
    for ln in zf.read(inm).decode("utf-8", errors="replace").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        ps = s.split()
        k = (ps[0], int(ps[3][:4]))
        if k in TABLE_A1 and k not in all_ua[2021]:
            B, _, ms, me = TABLE_A1[k]
            if (ps[1][4:], ps[3][4:]) == (ms, me):
                assert int(ps[11]) == B and int(ps[12]) == 1000 and int(ps[13]) == 5 and int(ps[14]) == 10 * B
                i_ok += 1
print("r2021 intermediate matches (R=B, rho=1000, dq=5, W=10B):", i_ok)

# r2021 error ratio & C3 check
ua21 = all_ua[2021]
e2_vals = [((45.0**2 + (0.02 * ua21[k]["we"])**2)**0.5) for k in ua21]
ratios = [ua21[k]["err"] / e for k, e in zip(ua21, e2_vals)]
print(f"r2021 mean(E_2%)={mean(e2_vals):.2f}, archive/mean={mean(r['err'] for r in ua21.values())/mean(e2_vals):.3f}, "
      f"row min/med/max={min(ratios):.3f}/{median(ratios):.3f}/{max(ratios):.3f}")
c3_ok = sum(1 for r in ua21.values() if (18 * abs(r["raw"])) // 100 == r["derr"])
print(f"C3 trunc(0.02*9*|R|) hits: {c3_ok}/109")
# Precision test on r2021
for k in range(5):
    sc = 10**k
    den = 100 * sc
    d_miss = sum(1 for r in ua21.values() if (18 * ((10 * abs(r["we"]) * sc + 4) // 9)) // den != r["derr"])
    e_miss = [key for key, r in ua21.items() if isqrt((45 * den)**2 + (18 * ((10 * abs(r["we"]) * sc + 4) // 9))**2) // den != r["err"]]
    print(f"  round(10|W|/9, {k}): D_miss={d_miss}, E_miss={e_miss}")
