"""Independent partitioned net-density integration for TX2011 + Richards et al. (2023) Table S3 rows 4-6.

Net density anomaly (%) at each depth:  D = R (v - vbar) + C (I - Ibar)
  v  : TX2011 dVs (%) relative to TX2011_ref;  I = 1 where v < thr (LLVP mask)
  bar: global area-weighted mean at that depth (so the global mean of D is 0 -> PREM mean)
  LLM (h in [0,191] km): R = 0.10, C = delta_rho_c(LLM); ULM (h in [191,891] km): R = 0.40, C = delta_rho_c(ULM)
Region mean from h = 0 to L, weight rho_PREM(r) r^2 dh * cos(lat) over masked cells.
Africa sector: grid longitude in [-80, 100); Pacific: the rest.
Depth handling: 'nearest' (piecewise constant around each sample) or 'linear' (interpolate v in depth).
usage: tx_partition.py tx2011.nc
"""
import sys
import numpy as np
import netCDF4

ROWS = {"S10": (0.4, 0.6), "F10V1": (1.0, 0.0), "F10V2": (0.8, 0.2)}  # (C_LLM, C_ULM) in %
R_LLM, R_ULM = 0.10, 0.40
RCMB, RE, ZCMB = 3480.0, 6371.0, 2891.0


def prem_rho(r):
    x = r / RE
    return 7.9565 - 6.4761 * x + 5.5283 * x**2 - 3.0807 * x**3


d = netCDF4.Dataset(sys.argv[1])
dep = np.array(d["depth"][:], float)
lat = np.array(d["latitude"][:], float)
lon = np.array(d["longitude"][:], float)
dvs = np.ma.filled(d["dvs"][:], np.nan).astype(float)
assert not np.isnan(dvs[dep >= 1800]).any()
print("deep sample depths:", dep[dep >= 1900])
w_area = np.cos(np.radians(lat))[:, None] * np.ones((1, lon.size))
afr = ((lon >= -80) & (lon < 100))[None, :] * np.ones((lat.size, 1), bool)
pac = ~afr

dh = 0.5
hs = np.arange(dh / 2, 900, dh)  # fine heights above CMB (slice midpoints)
hb = hs + dh / 2  # slice tops: cumulative value k covers h in [0, hb[k]]


def vfield(h, mode, scale=1.0):
    z = ZCMB - h
    if mode == "nearest":
        k = np.argmin(np.abs(dep - z))
        return scale * dvs[k]
    k = np.searchsorted(dep, z)
    k = min(max(k, 1), dep.size - 1)
    z0, z1 = dep[k - 1], dep[k]
    t = min(max((z - z0) / (z1 - z0), 0.0), 1.0)
    return scale * ((1 - t) * dvs[k - 1] + t * dvs[k])


def run(mode="nearest", scale=1.0, thr_llm=-0.65, thr_ulm=-0.65):
    out = {}
    for name, (cl, cu) in ROWS.items():
        acc = {"afr": [0.0, 0.0], "pac": [0.0, 0.0]}
        curves = {"afr": [], "pac": [], "all": []}
        for h in hs:
            v = vfield(h, mode, scale)
            llm = h < 191.0
            thr = thr_llm if llm else thr_ulm
            I = (v < thr).astype(float)
            R, C = (R_LLM, cl) if llm else (R_ULM, cu)
            vbar = (v * w_area).sum() / w_area.sum()
            Ibar = (I * w_area).sum() / w_area.sum()
            D = R * (v - vbar) + C * (I - Ibar)
            r = RCMB + h
            wr = prem_rho(r) * r**2 * dh
            for key, sec in (("afr", afr), ("pac", pac)):
                m = (I > 0) & sec
                acc[key][0] += wr * (D * w_area)[m].sum()
                acc[key][1] += wr * w_area[m].sum()
            for key in ("afr", "pac"):
                curves[key].append(acc[key][0] / acc[key][1] if acc[key][1] else np.nan)
            curves["all"].append((acc["afr"][0] + acc["pac"][0]) / (acc["afr"][1] + acc["pac"][1]))
        out[name] = {k: np.array(v) for k, v in curves.items()}
    return out


def at(curve, L):
    return np.interp(L, hb, curve)


def zero_cross(curve, hmin=200.0):
    s = np.sign(curve)
    idx = np.where((hb[:-1] >= hmin) & (s[:-1] != s[1:]))[0]
    # linear interpolation between consecutive slice tops
    return [round(float(hb[i] - curve[i] * dh / (curve[i + 1] - curve[i])), 2) for i in idx][:3]


def report(tag, res, Ls=(191, 391, 480, 891)):
    print(f"\n=== {tag}")
    print("L    | Africa S10/F10V1/F10V2 | Pacific S10/F10V1/F10V2 | Combined")
    for L in Ls:
        row = []
        for key in ("afr", "pac", "all"):
            row.append(" / ".join(f"{at(res[n][key], L):+.4f}" for n in ROWS))
        print(f"{L:4d} | " + " | ".join(row))
    for n in ("F10V1", "F10V2"):
        print(f"zero crossings (h>=200) {n}: Africa {zero_cross(res[n]['afr'])}  Pacific {zero_cross(res[n]['pac'])}")


for mode in ("nearest", "linear"):
    report(f"mode={mode}, thr=-0.65, scale=1", run(mode))

print("\n--- sensitivity at L=480 km (F10V1, F10V2): Africa, Pacific")
for mode in ("nearest", "linear"):
    for scale in (0.85, 0.90, 1.00, 1.10, 1.15):
        res = run(mode, scale=scale)
        print(mode, f"scale={scale:.2f}", " ".join(f"{n}: A{at(res[n]['afr'],480):+.4f} P{at(res[n]['pac'],480):+.4f}" for n in ("F10V1", "F10V2")))
    for tl, tu in ((-0.80, -0.80), (-0.50, -0.50), (-0.80, -0.50), (-0.50, -0.80)):
        res = run(mode, thr_llm=tl, thr_ulm=tu)
        print(mode, f"thr LLM {tl} ULM {tu}", " ".join(f"{n}: A{at(res[n]['afr'],480):+.4f} P{at(res[n]['pac'],480):+.4f}" for n in ("F10V1", "F10V2")),
              f"| F10V1 Afr L=391 {at(res['F10V1']['afr'],391):+.4f}")
