"""Chen-Sreenivasan near-wall peak law vs Rome pipe DNS B-G (turbulence-limit).

Usage:
  python -I tl_cs.py predict OUTDIR          # stage 1: zero-parameter predictions, no data read
  python -I tl_cs.py fit DATA OUTDIR         # stage 1b: read B-E only, save hold-out predictions for F,G
  python -I tl_cs.py analyze DATA OUTDIR     # stage 2: read stat_new profiles, compare and fit

DATA holds stat_new/Pipe_profiles_Retau{500,...,12000}.dat from
https://newton.dma.uniroma1.it/pipe/ (CC BY 4.0, Pirozzoli 2024 JFM 989 A5).
P = peak of column 4 (<u_z'^2>+, a variance) in 5 <= y+ <= 40: grid max, then
exact parabola through the max and its two neighbours (in y+).
"""
import hashlib, json, math, os, sys
import numpy as np

# Published constants (P = Pinf - gam * Re_tau^(-1/4))
LAWS = {
    # CS2021 JFM 908 R3, eq. (4.2): alpha(1/4 - beta Re^-1/4), alpha~46, beta~0.42
    "CS21": (46 / 4, 46 * 0.42),
    # CS2022 JFM 933 A20, table 1, u'^2_p, pipe column: 11.5, 19.3
    "CS22pipe": (11.5, 19.3),
    # CS2021 section 5, eq. (5.9): alpha ~ y_p^2/4 = 49 for y_p = 14 (same beta)
    "CS21a49": (49 / 4, 49 * 0.42),
}
CASES = ["B", "C", "D", "E", "F", "G"]
FILES = {c: f"stat_new/Pipe_profiles_Retau{r}.dat" for c, r in
         zip(CASES, [500, 1140, 2000, 3000, 6000, 12000])}
RE = dict(zip(CASES, [495.6, 1132.2, 1972.0, 3026.8, 6006.4, 12054.5]))   # README CASES table
TAV = dict(zip(CASES, [192.9, 50.4, 45.1, 26.9, 18.2, 6.99]))             # T u_tau/R, README
# Yao et al. 2023 (OPENPIPEFLOW, Zenodo 22769112): three-point peaks and file stdev at the
# grid-max row, as extracted independently in records pipe-y5197-drift and
# 20261226-151209-ephemeral6-e743 (identical to all printed digits). Not re-downloaded here.
Y = {"Y549": (549, 7.59121, 0.02168), "Y998": (998, 7.96943, 0.01841),
     "Y2001": (2001, 8.52247, 0.02162), "Y5197": (5197, 9.11501, 0.01969)}
# 793e error settings: sigma^2 = s^2/T + 0.004^2 + e^2
SETS = {"S1": (0.0625, 0.0), "S2": (0.125, 0.0), "S2b": (0.125, 0.025), "S3": (0.125, 0.077)}


def law(re, pinf, gam):
    return pinf - gam * np.asarray(re, float) ** -0.25


def predict(out):
    pred = {k: {c: float(law(RE[c], *v)) for c in CASES} for k, v in LAWS.items()}
    for k, v in LAWS.items():
        pred[k].update({n: float(law(t[0], *v)) for n, t in Y.items()})
    pred["_note"] = "zero-parameter; Re_tau from README CASES table / Yao et al. table 1"
    with open(os.path.join(out, "predictions_CS.json"), "w", newline="\n") as f:
        json.dump(pred, f, indent=1)
    for k in LAWS:
        print(k, "Pinf=%.4f gam=%.4f" % LAWS[k], " ".join("%s %.5f" % (c, pred[k][c]) for c in CASES))


def peak(path):
    d = np.array([[float(x) for x in ln.split()] for ln in open(path)
                  if ln.strip() and not ln.lstrip().startswith(("%", "#"))])
    y, v = d[:, 0], d[:, 3]
    w = np.where((y >= 5) & (y <= 40))[0]
    i = w[np.argmax(v[w])]
    assert i not in (w[0], w[-1]), "peak at window edge"
    a, b, c = np.polyfit(y[i - 1:i + 2], v[i - 1:i + 2], 2)
    yq = -b / (2 * a)
    assert a < 0 and y[i - 1] < yq < y[i + 1]
    return float(y[i]), float(v[i]), float(yq), float(np.polyval([a, b, c], yq))


def wall_coef(path, ymax=0.5):
    """D_w+ of CS2021 sec. 2: u'u'+ = D_w+ y+^2 + ...; fit u'u'+/y+^2 = D + c y+ for y+ <= ymax."""
    d = np.array([[float(x) for x in ln.split()] for ln in open(path)
                  if ln.strip() and not ln.lstrip().startswith(("%", "#"))])
    y, v = d[:, 0], d[:, 3]
    w = y <= ymax
    c, D = np.polyfit(y[w], v[w] / y[w] ** 2, 1)
    return float(D), int(w.sum())


def holdout_fit(tr, re_tr, p_tr, re_out):
    """Fit the hold-out models on training cases only; return params and predictions at re_out."""
    x, xo = np.asarray(re_tr, float) ** -0.25, np.asarray(re_out, float) ** -0.25
    g = LAWS["CS21"][1]
    off = float(np.mean(p_tr + g * x))                           # (a1) Pinf free, gam fixed
    gb = float(np.mean((11.5 - p_tr) * x) / np.mean(x ** 2))      # (a2) gam free, Pinf=11.5
    cb = np.polyfit(-x, p_tr, 1)                                  # (b) both free = topic baseline
    L = np.polyfit(np.log(re_tr), p_tr, 1)
    m = {"zero-param CS21": ((11.5, g), law(re_out, 11.5, g)),
         "(a1) Pinf free": ((off, g), off - g * xo),
         "(a2) gam free": ((11.5, gb), 11.5 - gb * xo),
         "(b) both free": ((float(cb[1]), float(cb[0])), np.polyval(cb, -xo)),
         "log baseline": ((float(L[1]), float(L[0])), np.polyval(L, np.log(re_out)))}
    return {k: {"train": tr, "params": list(par), "pred": [float(v) for v in pp]} for k, (par, pp) in m.items()}


def fit(data, out):
    """Stage 1b: read only B-E, fit, save F,G predictions before F,G are read."""
    P, H = {}, {}
    for c in "BCDE":
        fp = os.path.join(data, FILES[c])
        H[c] = hashlib.sha256(open(fp, "rb").read()).hexdigest()
        P[c] = peak(fp)[3]
    res = {"_note": "fitted on training cases only; pred = [F, G]; F,G files not read", "sha256": H}
    for tr in ("BCDE", "CDE"):
        res[tr] = holdout_fit(tr, [RE[c] for c in tr], np.array([P[c] for c in tr]), [RE["F"], RE["G"]])
    with open(os.path.join(out, "predictions_holdout.json"), "w", newline="\n") as f:
        json.dump(res, f, indent=1)
    for tr in ("BCDE", "CDE"):
        for k, v in res[tr].items():
            print(tr, k, v["params"], v["pred"])


def wls(X, P, sig):
    W = 1 / np.asarray(sig) ** 2
    A = X * np.sqrt(W)[:, None]
    coef, *_ = np.linalg.lstsq(A, P * np.sqrt(W), rcond=None)
    cov = np.linalg.inv(A.T @ A)
    chi2 = float(np.sum(W * (P - X @ coef) ** 2))
    return coef, cov, chi2


def chi2_sf(x, k):
    from scipy.stats import chi2
    return float(chi2.sf(x, k))


def analyze(data, out):
    with open(os.path.join(out, "predictions_CS.json")) as f:
        pred = json.load(f)
    log = []
    pr = lambda *a: (print(*a), log.append(" ".join(str(x) for x in a)))
    P, yq = {}, {}
    pr("## 1. Peaks (stat_new, column 4 = variance; Re_tau = README table)")
    for c in CASES:
        fp = os.path.join(data, FILES[c])
        h = hashlib.sha256(open(fp, "rb").read()).hexdigest()
        yg, vg, yy, pp = peak(fp)
        P[c], yq[c] = pp, yy
        pr(f"{c} {FILES[c]} sha256={h} Re={RE[c]} grid=({yg:.5f},{vg:.6f}) quad=({yy:.5f},{pp:.6f})")
    re = np.array([RE[c] for c in CASES]); p = np.array([P[c] for c in CASES])
    x = re ** -0.25
    T = np.array([TAV[c] for c in CASES])
    sig = {k: np.sqrt(s * s / T + 0.004 ** 2 + e * e) for k, (s, e) in SETS.items()}
    idx = {n: [CASES.index(c) for c in n] for n in ["BCDEFG", "CDEFG", "BCDE", "CDE", "DEFG"]}

    pr("\n## 2. Zero-parameter predictions (saved before stage 2) vs data")
    for k, (pinf, gam) in LAWS.items():
        pz = np.array([pred[k][c] for c in CASES])
        assert np.allclose(pz, law(re, pinf, gam))
        r = p - pz
        pr(f"{k}: Pinf={pinf:.4f} gam={gam:.4f}")
        pr("  pred " + " ".join(f"{c} {v:.4f}" for c, v in zip(CASES, pz)))
        pr("  obs-pred " + " ".join(f"{c} {v:+.4f}" for c, v in zip(CASES, r)))
        pr(f"  rms B-G {np.sqrt(np.mean(r**2)):.4f}  rms C-G {np.sqrt(np.mean(r[1:]**2)):.4f}"
           f"  mean C-G {np.mean(r[1:]):+.4f}  sd C-G {np.std(r[1:], ddof=1):.4f}")
        for sk, sg in sig.items():
            c6 = float(np.sum((r / sg) ** 2)); c5 = float(np.sum((r[1:] / sg[1:]) ** 2))
            pr(f"  {sk}: chi2 B-G {c6:.1f}/6 (p={chi2_sf(c6, 6):.2g})  C-G {c5:.1f}/5 (p={chi2_sf(c5, 5):.2g})")
        ry = {n: t[1] - pred[k][n] for n, t in Y.items()}
        pr("  Yao obs-pred " + " ".join(f"{n} {v:+.4f}" for n, v in ry.items()))

    pr("\n## 3. Local coefficient between adjacent cases: d_loc = (P_j-P_i)/(x_i-x_j), x=Re^-1/4")
    for i in range(5):
        dl = (p[i + 1] - p[i]) / (x[i] - x[i + 1])
        se = {k: math.hypot(sig[k][i], sig[k][i + 1]) / (x[i] - x[i + 1]) for k in ("S1", "S2")}
        pr(f"  {CASES[i]}{CASES[i+1]}: {dl:.2f}  (+-1sd S1 {se['S1']:.2f}, S2 {se['S2']:.2f})")
    yr = [Y[n][0] for n in Y]; yp = [Y[n][1] for n in Y]; ys = [Y[n][2] for n in Y]
    for i in range(3):
        xi, xj = yr[i] ** -0.25, yr[i + 1] ** -0.25
        pr(f"  {list(Y)[i]}-{list(Y)[i+1]}: {(yp[i+1]-yp[i])/(xi-xj):.2f}"
           f"  (+-1sd {math.hypot(ys[i], ys[i+1])/(xi-xj):.2f})")

    pr("\n## 4. Hold-out F,G from B-E (unweighted, as in 36cb); predictions read from"
       " predictions_holdout.json (stage 1b, B-E only); obs - pred")
    tr = idx["BCDE"]
    with open(os.path.join(out, "predictions_holdout.json")) as f:
        hold = json.load(f)

    def holdout(sub, tag):
        ii = idx[sub]
        chk = holdout_fit(sub, re[ii], p[ii], re[4:])
        for name, h in hold[sub].items():
            par, pfg = h["params"], np.array(h["pred"])
            assert np.allclose(pfg, chk[name]["pred"], rtol=0, atol=1e-12)
            pa = (par[0] - par[1] * x if name != "log baseline" else np.polyval(par[::-1], np.log(re)))
            r = p - pa
            pr(f"  [{tag}] {name:16s} {'%.4f, %.5f' % tuple(par):20s} train-rms {np.sqrt(np.mean(r[ii]**2)):.4f}"
               f"  saved F {pfg[0]:.4f} G {pfg[1]:.4f}  obs-pred F {p[4]-pfg[0]:+.4f}  G {p[5]-pfg[1]:+.4f}"
               f"  MAE(F,G) {np.mean(np.abs(p[4:]-pfg)):.4f}")
    holdout("BCDE", "B-E")
    pr("  post hoc (B excluded after seeing section 2):")
    holdout("CDE", "C-E")

    pr("\n## 5. Weighted fits: Pinf - gam x, with gam fixed (=19.32) or free")
    for sub in ["BCDEFG", "CDEFG", "DEFG"]:
        ii = idx[sub]
        for sk, sg in sig.items():
            X2 = np.column_stack([np.ones(len(ii)), -x[ii]])
            c2, cv2, ch2 = wls(X2, p[ii], sg[ii])
            c1, cv1, ch1 = wls(np.ones((len(ii), 1)), p[ii] + 19.32 * x[ii], sg[ii])
            c0 = float(np.sum(((p[ii] - law(re[ii], 11.5, 19.32)) / sg[ii]) ** 2))
            k = len(ii)
            pr(f"  {sub:6s} {sk:3s}: free gam={c2[1]:.2f}+-{np.sqrt(cv2[1,1]):.2f} Pinf={c2[0]:.3f}+-{np.sqrt(cv2[0,0]):.3f}"
               f" chi2={ch2:.2f}/{k-2} | gam=19.32: Pinf={c1[0]:.3f}+-{np.sqrt(cv1[0,0]):.3f}"
               f" chi2={ch1:.2f}/{k-1} (p={chi2_sf(ch1, k-1):.2g}, dchi2 vs free {ch1-ch2:.2f}, p1={chi2_sf(ch1-ch2, 1):.2g})"
               f" | zero-param chi2={c0:.1f}/{k}")
    # Yao Y998-Y5197 alone, and joint with Rome C-G (separate intercepts, common gam)
    yy_ = np.array(yp[1:]); yx = np.array(yr[1:], float) ** -0.25; ysg = np.sqrt(np.array(ys[1:]) ** 2 + 0.004 ** 2)
    c2, cv2, ch2 = wls(np.column_stack([np.ones(3), -yx]), yy_, ysg)
    c1, cv1, ch1 = wls(np.ones((3, 1)), yy_ + 19.32 * yx, ysg)
    pr(f"  Y998-Y5197 file s: free gam={c2[1]:.2f}+-{np.sqrt(cv2[1,1]):.2f} chi2={ch2:.2f}/1 |"
       f" gam=19.32: Pinf={c1[0]:.3f} chi2={ch1:.2f}/2 (p={chi2_sf(ch1, 2):.2g})")
    ii = idx["CDEFG"]
    for sk in SETS:
        Xr = np.column_stack([np.ones(5), np.zeros(5), -x[ii]])
        Xy = np.column_stack([np.zeros(3), np.ones(3), -yx])
        X = np.vstack([Xr, Xy]); PP = np.concatenate([p[ii], yy_])
        sg = np.concatenate([sig[sk][ii], ysg])
        c3, cv3, ch3 = wls(X, PP, sg)
        c1, cv1, ch1 = wls(X[:, :2], PP + 19.32 * np.concatenate([x[ii], yx]), sg)
        pr(f"  C-G+Y998-Y5197 {sk}: free gam={c3[2]:.2f}+-{np.sqrt(cv3[2,2]):.2f} chi2={ch3:.2f}/5 |"
           f" gam=19.32: Pinf Rome {c1[0]:.3f}, Yao {c1[1]:.3f}, chi2={ch1:.2f}/6 (p={chi2_sf(ch1, 6):.2g})")
    # sensitivity: drop Y998 (covariance-column anomaly noted in pipe-y5197-drift / e743)
    c2, cv2, _ = wls(np.column_stack([np.ones(2), -yx[1:]]), yy_[1:], ysg[1:])
    pr(f"  Y2001-Y5197 only (Y998 dropped): gam={c2[1]:.2f}+-{np.sqrt(cv2[1,1]):.2f}")
    for sk in ("S1", "S2"):
        X = np.vstack([np.column_stack([np.ones(5), np.zeros(5), -x[ii]]),
                       np.column_stack([np.zeros(2), np.ones(2), -yx[1:]])])
        c3, cv3, ch3 = wls(X, np.concatenate([p[ii], yy_[1:]]), np.concatenate([sig[sk][ii], ysg[1:]]))
        pr(f"  C-G+Y2001-Y5197 {sk}: free gam={c3[2]:.2f}+-{np.sqrt(cv3[2,2]):.2f} chi2={ch3:.2f}/4")

    pr("\n## 5b. Next case with gam fixed at 19.32 and Pinf from the C-G weighted fit (S2)")
    ii = idx["CDEFG"]
    c1, cv1, _ = wls(np.ones((5, 1)), p[ii] + 19.32 * x[ii], sig["S2"][ii])
    for rn in (20000, 24000):
        pr(f"  Re={rn}: {c1[0] - 19.32 * rn ** -0.25:.4f} +- {np.sqrt(cv1[0,0]):.4f} (Pinf error only);"
           f" zero-param {law(rn, 11.5, 19.32):.4f}; increment from G {19.32 * (x[5] - rn ** -0.25):.4f}")

    pr("\n## 6. Controls")
    ps = law(re, 11.5, 19.32)
    cb = np.polyfit(-x, ps, 1)
    pr(f"  synthetic CS21 data, 2-param fit B-G: Pinf={cb[1]:.12f} gam={cb[0]:.12f}")
    off = np.mean(ps[tr] + 19.32 * x[tr]); pr(f"  synthetic, (a1) B-E: Pinf={off:.12f}")
    pl = law(2 * re, 11.5, 19.32)
    pr("  Re misdefined with diameter (2 Re_tau): obs-pred " +
       " ".join(f"{c} {v:+.4f}" for c, v in zip(CASES, p - pl)) +
       f"  rms C-G {np.sqrt(np.mean((p-pl)[1:]**2)):.4f}")
    pr(f"  shift of zero-param prediction from 2x Re: {np.min(pl-ps):.4f}..{np.max(pl-ps):.4f}"
       f" (= gam (1-2^-1/4) Re^-1/4)")
    pr("  peak positions (quad y+): " + " ".join(f"{c} {yq[c]:.3f}" for c in CASES))
    pr("  alpha = y_p^2/4 from these positions: " +
       " ".join(f"{c} {yq[c]**2/4:.1f}" for c in CASES) + "  (CS21 eq. 5.9a; not used in fits)")

    pr("\n## 6b. CS21 eq. (5.8) u'u'_p ~ (y_p^2/4) D_w with D_w measured from the same profile")
    pr("  D_w: intercept of u'u'+/y+^2 = D + c y+ fitted on y+ <= 0.5 (CS21 sec. 2: u'u'+ = D_w y+^2 + ...)")
    for c in CASES:
        fp = os.path.join(data, FILES[c])
        D, n = wall_coef(fp)
        D2, _ = wall_coef(fp, 1.0)
        dch = 0.25 - 0.42 * RE[c] ** -0.25
        p58 = yq[c] ** 2 / 4 * D
        pr(f"  {c}: D_w={D:.5f} (n={n}; y+<=1: {D2:.5f})  channel 1/4-0.42Re^-1/4={dch:.5f}"
           f"  (5.8) pred={p58:.3f} obs/pred={P[c]/p58:.4f}  D_w needed to match obs={P[c]/(yq[c]**2/4):.5f}"
           f"  y_p needed with measured D_w={2*math.sqrt(P[c]/D):.3f}  alpha_eff=P/D_w={P[c]/D:.2f}")
    with open(os.path.join(out, "tl_cs.log"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "predict":
        predict(sys.argv[2])
    elif sys.argv[1] == "fit":
        fit(sys.argv[2], sys.argv[3])
    else:
        analyze(sys.argv[2], sys.argv[3])
