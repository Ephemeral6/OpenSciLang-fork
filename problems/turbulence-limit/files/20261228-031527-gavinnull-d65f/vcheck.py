"""Independent recheck of the machine-readable parts of pipe-experiment-peaks.
Usage: python -I vcheck.py DATA_DIR   (numpy, scipy)
DATA_DIR holds Pipe_profiles_Retau*.dat, specth_Retau*_yp15.dat, spr/ and hi/ unzipped."""
import sys, os, glob, json
import numpy as np
from scipy.interpolate import CubicSpline

D = sys.argv[1]
LO, HI = 5.0, 40.0
CASES = [("B", 500, 495.6), ("C", 1140, 1132.2), ("D", 2000, 1972.0),
         ("E", 3000, 3026.8), ("F", 6000, 6006.4), ("G", 12000, 12054.5)]
out = {}

def win(y, v):
    m = (y >= LO) & (y <= HI)
    return y[m], v[m]

def peak3(y, v):
    i = int(np.argmax(np.where((y >= LO) & (y <= HI), v, -np.inf)))
    x, f = y[i-1:i+2], v[i-1:i+2]
    c = np.polyfit(x, f, 2)
    xv = -c[1] / (2 * c[0])
    return i, float(np.polyval(c, xv)), float(xv)

# ---------- 1. Rome DNS ----------
rome = {}
for k, tag, re in CASES:
    a = np.loadtxt(os.path.join(D, f"Pipe_profiles_Retau{tag}.dat"), comments="%")
    y, v = a[:, 0], a[:, 3]
    i, p3, yp = peak3(y, v)
    rome[k] = dict(re=re, y=y, v=v, disc=float(v[i]), ydisc=float(y[i]), p3=p3, yp3=yp)
out["rome_peaks"] = {k: [r["re"], round(r["disc"], 5), round(r["p3"], 5), round(r["yp3"], 3)] for k, r in rome.items()}

def fit(keys):
    r = np.array([rome[k]["re"] for k in keys]); p = np.array([rome[k]["p3"] for k in keys])
    A = np.vstack([np.ones_like(r), np.log(r)]).T
    a, b = np.linalg.lstsq(A, p, rcond=None)[0]
    B = np.vstack([np.ones_like(r), -r ** -0.25]).T
    c, d = np.linalg.lstsq(B, p, rcond=None)[0]
    return a, b, c, d

L = lambda f, r: f[0] + f[1] * np.log(r)
Pw = lambda f, r: f[2] - f[3] * r ** -0.25
fits = {"B-G": fit("BCDEFG"), "B-F": fit("BCDEF"), "B-E": fit("BCDE")}
out["fits"] = {n: [round(x, 6) for x in f] for n, f in fits.items()}
REQ = [20750, 22892, 37558, 44700, 20250, 37690, 10480, 11040]
out["gaps"] = {n: {str(r): round(float(L(f, r) - Pw(f, r)), 6) for r in REQ} for n, f in fits.items()}
out["BG_at_20750"] = [round(float(L(fits["B-G"], 20750)), 4), round(float(Pw(fits["B-G"], 20750)), 4)]
fe = fits["B-E"]
out["BE_extrap_err"] = {k: [round(float(L(fe, rome[k]["re"]) - rome[k]["p3"]), 4),
                            round(float(Pw(fe, rome[k]["re"]) - rome[k]["p3"]), 4)] for k in "FG"}
# ln(2Re) negative control
r = np.array([rome[k]["re"] for k in "BCDEFG"]); p = np.array([rome[k]["p3"] for k in "BCDEFG"])
a2 = np.linalg.lstsq(np.vstack([np.ones(6), np.log(2 * r)]).T, p, rcond=None)[0]
d2 = np.linalg.lstsq(np.vstack([np.ones(6), -(2 * r) ** -0.25]).T, p, rcond=None)[0]
out["neg_ln2Re"] = [round(a2[0], 4), round(d2[1], 3)]

# ---------- 2. Superpipe ----------
SP = os.path.join(D, "spr", "Smooth pipe data")
spr = {}
nrows = 0
for i in range(1, 10):
    pr = {}
    for line in open(os.path.join(SP, f"Properties__Case{i}.txt")):
        parts = line.strip().split("\t")
        parts = [q for q in parts if q.strip()]
        if len(parts) >= 2:
            pr[parts[0].strip()] = parts[-1].strip()
    ut = float(pr["Friction velocity [m/s]"]); nu = float(pr["Kinematic viscosity [m^2/s]"])
    R = float(pr["Pipe radius [mm]"]) * 1e-3; ell = float(pr["Sensor length [um]"]) * 1e-6
    ks = float(pr["Roughnes rms [um]"]) * 1e-6
    a = np.loadtxt(os.path.join(SP, f"Statistics_Case{i}.txt"), skiprows=1)
    nrows += len(a)
    y, v = a[:, 2], a[:, 4]
    yw, vw = win(y, v)
    rec = dict(re_file=float(pr["Friction Reynolds number"]), re=round(ut * R / nu, 1),
               re_diam=round(ut * 2 * R / nu, 1), lplus=round(ut * ell / nu, 2),
               ks_plus=round(ut * ks / nu, 4), y1=float(y[0]), nwin=int(len(yw)))
    if len(yw):
        j = int(np.argmax(vw)); rec.update(peak=float(vw[j]), ypk=float(yw[j]),
                                          peak_is_first_window_pt=bool(j == 0), peak_is_first_pt=bool(yw[j] == y[0]))
    spr[i] = rec
    spr[i]["_y"], spr[i]["_v"] = y, v
out["superpipe_rows"] = nrows
out["superpipe"] = {i: {k: x for k, x in s.items() if not k.startswith("_")} for i, s in spr.items()}

# ---------- 3. Hi-Reff ----------
def readhi(path):
    lines = open(path, encoding="latin-1").read().splitlines()
    h = [float(x) for x in lines[1].split("\t") if x.strip()]
    rows = [[float(x) for x in ln.split("\t") if x.strip()] for ln in lines[3:] if ln.strip()]
    return h, rows
order = ["1000", "2000", "3000", "4000", "6000", None, "11000", "14000", "20000"]
hi = {}
for ver, dia, eighth in (("2022", 0.100, "8600"), ("2023", 0.10078, "8800")):
    lst = []
    for t in order:
        t = t or eighth
        h, rows = readhi(os.path.join(D, "hi", f"Streamwise component {ver}", f"Ret{t}.txt"))
        ut, nu, rehdr = h[:3]
        a = np.array([[rw[0], rw[1], rw[-1]] for rw in rows])
        y, yr, v = a[:, 0], a[:, 1], a[:, 2]
        yw, vw = win(y, v)
        j = int(np.argmax(vw))
        ratio = y / yr
        lst.append(dict(file=f"Ret{t}.txt", re_hdr=rehdr, re=round(ut * dia / 2 / nu, 1), rows=len(a), nwin=int(len(yw)),
                        peak=float(vw[j]), ypk=float(yw[j]), med_ratio=round(float(np.median(ratio)), 2),
                        n_dev01=int(np.sum(np.abs(ratio / rehdr - 1) > 1e-3)),
                        maxdev_win=float(np.max(np.abs(ratio[(y >= LO) & (y <= HI)] / rehdr - 1))),
                        _yw=yw, _vw=vw, _y=y, _v=v, _ratio=ratio))
    hi[ver] = lst
out["hireff_rows"] = {v: sum(c["rows"] for c in l) for v, l in hi.items()}
out["hireff_win"] = {v: sum(c["nwin"] for c in l) for v, l in hi.items()}
out["hireff"] = {v: [{k: x for k, x in c.items() if not k.startswith("_")} for c in l] for v, l in hi.items()}
same_pairs = 0; same_peaks = 0
for c22, c23 in zip(hi["2022"], hi["2023"]):
    s22 = set(zip(c22["_yw"].tolist(), c22["_vw"].tolist()))
    s23 = set(zip(c23["_yw"].tolist(), c23["_vw"].tolist()))
    same_pairs += len(s22 & s23)
    same_peaks += int(c22["peak"] == c23["peak"] and c22["ypk"] == c23["ypk"])
out["hireff_same_window_pairs"] = same_pairs
out["hireff_same_peaks"] = same_peaks
c22, c23 = hi["2022"][2], hi["2023"][2]
out["hireff_2952_2959"] = dict(same_V_window=len(set(c22["_vw"].tolist()) & set(c23["_vw"].tolist())),
                               same_pairs_window=len(set(zip(c22["_yw"].tolist(), c22["_vw"].tolist())) & set(zip(c23["_yw"].tolist(), c23["_vw"].tolist()))),
                               same_V_all=len(set(c22["_v"].tolist()) & set(c23["_v"].tolist())))
# all-profile pairs (whole file) too
out["hireff_same_pairs_wholefile"] = sum(len(set(zip(a["_y"].tolist(), a["_v"].tolist())) & set(zip(b["_y"].tolist(), b["_v"].tolist()))) for a, b in zip(hi["2022"], hi["2023"]))

# ---------- 4. DNS resampled at experimental points ----------
lnre = np.log([rome[k]["re"] for k in "BCDEFG"])
splines = [CubicSpline(rome[k]["y"], rome[k]["v"], bc_type="natural") for k in "BCDEFG"]
p3s = [rome[k]["p3"] for k in "BCDEFG"]
def dns_at(re, yq):
    x = np.log(re)
    if x >= lnre[-1]:
        return splines[-1](yq), p3s[-1]
    j = int(np.searchsorted(lnre, x)) - 1; j = max(j, 0)
    w = (x - lnre[j]) / (lnre[j+1] - lnre[j])
    return (1 - w) * splines[j](yq) + w * splines[j+1](yq), (1 - w) * p3s[j] + w * p3s[j+1]
def offset(re, yw, vw, ref_re=None):
    re_dns = ref_re if ref_re else re
    s, p3 = dns_at(re_dns, yw)
    S0 = float(np.max(s))
    f = fits["B-G"]
    predL = float(L(f, re)) + S0 - p3; predP = float(Pw(f, re)) + S0 - p3
    pk = float(np.max(vw))
    return dict(S0_minus_P3=round(S0 - p3, 4), expL=round(pk - predL, 4), expP=round(pk - predP, 4), predL=predL, predP=predP, pk=pk)
offs = {}
for i in range(1, 7):
    s = spr[i]; yw, vw = win(s["_y"], s["_v"])
    offs[f"SP{s['re_file']:.0f}"] = offset(s["re_file"], yw, vw)
for c in hi["2022"]:
    offs[f"H22_{c['re_hdr']:.0f}"] = offset(c["re_hdr"], c["_yw"], c["_vw"])
for c in hi["2023"]:
    offs[f"H23_{c['re_hdr']:.0f}"] = offset(c["re_hdr"], c["_yw"], c["_vw"])
out["offsets"] = {k: {kk: (round(x, 4) if isinstance(x, float) else x) for kk, x in v.items()} for k, v in offs.items()}
def cross(h, s):
    a, b = offs[h], offs[s]
    raw = a["pk"] - b["pk"]
    return [round(raw, 6), round(raw - (a["predL"] - b["predL"]), 6), round(raw - (a["predP"] - b["predP"]), 6)]
out["cross"] = {"2084-1985": cross("H22_2084", "SP1985"), "11040-10480": cross("H22_11040", "SP10480"),
                "20750-20250": cross("H22_20750", "SP20250")}
# 3.4% pointwise
out["sp_3p4pct"] = {k: round(0.034 * offs[k]["pk"], 4) for k in ("SP10480", "SP20250", "SP37690")}

# ---------- 5. single-point azimuthal spectra at y+=15 ----------
spec = {}
for k, tag, re in CASES:
    a = np.loadtxt(os.path.join(D, f"specth_Retau{tag}_yp15.dat"), comments="#")
    lam, ne = a[:, 0], a[:, 4]
    n = np.arange(1, len(lam) + 1)
    rs = lam[0] / (2 * np.pi)
    En = ne / n
    def loss(lp):
        x = n * lp / (2 * (rs - 15))
        return float(np.sum(En * (1 - (np.sin(x) / x) ** 2)))
    y, v = rome[k]["y"], rome[k]["v"]
    # nearest 3 radial nodes (the stencil the spectrum header states); also the
    # stencil [j-1, j, j+1] with y[j] the first node >= 15, and a natural cubic spline
    near = sorted(np.argsort(np.abs(y - 15.0))[:3].tolist())
    j = int(np.searchsorted(y, 15.0))
    q15 = lambda idx: float(np.polyval(np.polyfit(y[idx], v[idx], 2), 15.0))
    v15, v15_alt = q15(near), q15([j-1, j, j+1])
    v15_spl = float(CubicSpline(y, v, bc_type="natural")(15.0))
    sE = float(np.sum(En))
    spec[k] = dict(rs=round(rs, 2), n_check=bool(np.allclose(lam[0] / lam[:5], n[:5], rtol=1e-6)), D21=round(loss(21.0), 4), D0=loss(1e-9),
                   nodes=[round(float(t), 3) for t in y[near]], V15=round(v15, 4), sumE=round(sE, 4),
                   V15_minus_sumE=round(v15 - sE, 4), alt_stencil_minus_sumE=round(v15_alt - sE, 4),
                   spline_minus_sumE=round(v15_spl - sE, 4))
out["spectra"] = spec

# ---------- 6. arithmetic on numbers printed in pipe-experiment-peaks (inputs typed from its text) ----------
cic = [(6699, 250), (6510, 500), (14768, 250), (14458, 500), (14369, 1000), (22892, 250),
       (22220, 1000), (23049, 1100), (30969, 250), (31086, 1100), (37558, 250)]
out["ciclope_lplus"] = {r: r * l / 450000 for r, l in cic}
out["laufer"] = dict(r1=25000 * np.sqrt(0.014260 / 8), r2=250000 * np.sqrt(0.009944 / 8), rms2=[2.618 ** 2, 2.646 ** 2])
out["bellani"] = [10.5 * 50 / 0.45, float(np.sqrt(2 / 1166))]
out["eq44_const"] = (15 + np.log(2)) / 16
kept, mean3 = 9.992, 9.350
gray = (3 * mean3 - kept) / 2
flip = {}
for nme, f in fits.items():
    l20, p20 = float(L(f, 20750)), float(Pw(f, 20750))
    m68 = 0.75 * kept + 0.25 * gray
    flip[nme] = dict(L=round(l20, 4), P=round(p20, 4), t_flip=round((kept - (l20 + p20) / 2) / (kept - gray), 4),
                     mean_6_8=round(m68, 4), nearer="log" if abs(m68 - l20) < abs(m68 - p20) else "pow",
                     d_kept=[round(abs(kept - l20), 3), round(abs(kept - p20), 3)], d_mean3=[round(abs(mean3 - l20), 3), round(abs(mean3 - p20), 3)])
out["hireff_flip"] = dict(gray_mean=round(gray, 4), **flip)
def smits(lp, vm, x):
    M = 6.13 * np.tanh(0.056 * lp) * np.tanh(0.0086 * lp + 0.0126)
    return vm * (1 + M / vm * (15 + np.log(2)) / np.log(np.exp(15) + np.exp(x)))
out["smits_selfcons"] = {r: [round(float(smits(r * l / 450000, vm, x)), 4), pub] for r, l, vm, x, pub in
                         [(6699, 250, 9.047, 14.90, 9.103), (22892, 250, 9.361, 14.63, 9.821),
                          (37558, 250, 9.095, 15.00, 10.052), (31086, 1100, 6.669, 14.57, 10.279)]}

json.dump(out, sys.stdout, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
