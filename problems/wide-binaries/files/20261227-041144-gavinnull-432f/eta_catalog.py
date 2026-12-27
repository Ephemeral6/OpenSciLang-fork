"""Per-pair eta = dvarpi_true/sigma_dvarpi in the El-Badry, Rix & Heintz (2021) eDR3 catalog
and the Newtonian tail bias implied by the catalog's own parallax-consistency cut.

Usage:
  python eta_catalog.py all_columns_catalog.fits.gz sample.csv model.json OUT.json

all_columns_catalog.fits.gz : Zenodo 4435257 v1 main table (CC BY 4.0)
sample.csv                  : problems/wide-binaries/files/wide-orbit-feasibility/sample.csv
                              (the 4762 pairs of record wide-high-acc, per-star eDR3 columns)
model.json                  : output of plxsel_model.py

Conventions: theta = 3600*pairdistance [arcsec]; sigma_dvarpi = sqrt(e1^2+e2^2) [mas];
b = 3 if theta > 4 arcsec else 6 (El-Badry et al. 2021 eq. 2);
varpi_w = inverse-variance weighted parallax [mas]; d = 1000/varpi_w [pc];
s = 1000*theta/varpi_w [au];  eta = theta*varpi_w/206265/sigma_dvarpi (their Sec. 5 dvarpi_true, eq. 13 of the arXiv PDF, over sigma).
"""
import json
import sys

import numpy as np

BINS_KAU = [(0.25, 0.5), (0.5, 1.0), (1.0, 1.5), (1.0, 2.0), (2.0, 5.0), (5.0, 10.0),
            (10.0, 20.0), (20.0, 30.0), (30.0, 50.0)]
ETA_THR = (0.1, 0.5, 1.0, 1.4, 3.0)
MODELS = [("thermal999", -1.0, 1.0, 0.0), ("thermal999", -1.5, 1.0, 0.0),
          ("uniform999", -1.0, 1.0, 0.0), ("a132_999", -1.0, 1.0, 0.0),
          ("thermal999", -1.0, 1.3, 0.0)]


def load_model(path):
    m = json.load(open(path))
    tab = {}
    for mod in m["models"]:
        key = (mod["emodel"], mod["gamma"], mod["b"], mod["f"], mod["xcut"])
        tab[key] = mod["grid"]
    return tab


def interp(grid, eta, field):
    """log-eta interpolation; eta below the first positive node uses eta = 0 value, above the last is clamped"""
    e = np.array([r["eta"] for r in grid])
    y = np.array([r[field] for r in grid], float)
    le = np.log10(e[1:])
    out = np.interp(np.log10(np.clip(eta, e[1], e[-1])), le, y[1:])
    out = np.where(eta < e[1], y[0], out)
    return out


def derived(p1, e1, p2, e2, pairdist):
    theta = 3600.0 * pairdist
    sd = np.hypot(e1, e2)
    b = np.where(theta > 4.0, 3.0, 6.0)
    w1, w2 = e1 ** -2, e2 ** -2
    pw = (w1 * p1 + w2 * p2) / (w1 + w2)
    s_au = 1000.0 * theta / pw
    d_pc = 1000.0 / pw
    eta = theta * pw / 206265.0 / sd
    return theta, sd, b, pw, s_au, d_pc, eta


def summarize(eta, b, tab, label, extra=None, d=None, sd=None):
    row = {"label": label, "N": int(len(eta))}
    if len(eta) == 0:
        return row
    if d is not None:
        row["d_q50_pc"], row["sigma_dvarpi_q50_mas"] = float(np.median(d)), float(np.median(sd))
    row["eta_q50"], row["eta_q90"], row["eta_q99"] = [float(x) for x in np.quantile(eta, [0.5, 0.9, 0.99])]
    row["eta_max"] = float(eta.max())
    for t in ETA_THR:
        row[f"frac_eta>{t}"] = float(np.mean(eta > t))
    row["n_b6"] = int(np.sum(b == 6))
    for em, gam, f, xc in MODELS:
        tag = f"{em}_g{gam}_f{f}"
        r1 = np.empty(len(eta)); r12 = np.empty(len(eta)); kp = np.empty(len(eta)); md = np.empty(len(eta))
        for bb in (3.0, 6.0):
            key = (em, gam, bb, f, xc)
            if key not in tab:
                key = (em, gam, 3.0, f, xc)  # f=1.3 only computed for b=3; b=6 pairs are a minority
            sel = b == bb
            g = tab[key]
            k0 = g[0]["keep"]
            r1[sel] = interp(g, eta[sel], "ratio_u>1.0")
            r12[sel] = interp(g, eta[sel], "ratio_u>1.2")
            kp[sel] = interp(g, eta[sel], "keep") / k0
            md[sel] = interp(g, eta[sel], "median") - g[0]["median"]
        row[f"{tag}:tail_ratio_u>1"] = float(r1.mean())
        row[f"{tag}:tail_ratio_u>1.2"] = float(r12.mean())
        row[f"{tag}:max_pair_ratio_u>1.2"] = float(r12.max())
        # first-order approximation of the shift of the bin median: mean of per-pair median shifts
        row[f"{tag}:median_shift_approx"] = float(md.mean())
        # Horvitz-Thompson: observed / reconstructed parent count, relative to the eta=0 retention
        row[f"{tag}:completeness"] = float(len(eta) / np.sum(1.0 / kp))
    if extra:
        row.update(extra)
    return row


def main():
    cat_path, sample_path, model_path, out_path = sys.argv[1:5]
    tab = load_model(model_path)
    res = {"catalog": cat_path.split("/")[-1], "bins_kau": BINS_KAU, "models": MODELS}

    # ---- wide-high-acc sample (4762 pairs) from the repository attachment ----
    S = np.genfromtxt(sample_path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    th, sd, b, pw, s_au, d_pc, eta = derived(S["parallax1"], S["parallax_error1"], S["parallax2"],
                                             S["parallax_error2"], S["pairdistance"])
    rows = []
    for lab in ("250-500", "500-1000", "1000-1500"):
        sel = S["bin_au"] == lab
        rows.append(summarize(eta[sel], b[sel], tab, f"wide-high-acc {lab} au",
                              {"s_range_au": [float(s_au[sel].min()), float(s_au[sel].max())]}, d=d_pc[sel], sd=sd[sel]))
    rows.append(summarize(eta, b, tab, "wide-high-acc all"))
    res["wide_high_acc"] = rows
    print(json.dumps(rows, indent=1), flush=True)

    # ---- full catalog ----
    from astropy.io import fits
    cols = ["parallax1", "parallax_error1", "parallax2", "parallax_error2", "pairdistance",
            "sep_AU", "R_chance_align", "ruwe1", "ruwe2"]
    with fits.open(cat_path, memmap=False) as hdul:
        data = hdul[1].data
        names = set(data.columns.names)
        missing = [c for c in cols if c not in names]
        assert not missing, missing
        C = {c: np.asarray(data[c], dtype=np.float64) for c in cols}
        ntot = len(data)
    del data
    th, sd, b, pw, s_au, d_pc, eta = derived(C["parallax1"], C["parallax_error1"], C["parallax2"],
                                             C["parallax_error2"], C["pairdistance"])
    dp = np.abs(C["parallax1"] - C["parallax2"])
    checks = {
        "n_rows": int(ntot),
        "n_violating_eq2": int(np.sum(dp >= b * sd)),
        "max_absdp_over_bsd": float(np.max(dp / (b * sd))),
        "n_theta_le4": int(np.sum(th <= 4.0)),
        # sep_AU column vs our s (they may use a different parallax); report the spread
        "sepAU_ratio_q": [float(x) for x in np.quantile(s_au / C["sep_AU"], [0.001, 0.5, 0.999])],
    }
    res["checks"] = checks
    print(json.dumps(checks, indent=1), flush=True)

    R = C["R_chance_align"]
    ruwe_ok = (C["ruwe1"] < 1.4) & (C["ruwe2"] < 1.4)
    selections = {
        "S0 all rows": np.ones(ntot, bool),
        "S1 R<0.1": R < 0.1,
        "S2 R<0.1, d<200pc": (R < 0.1) & (d_pc < 200),
        "S3 R<0.1, d<200pc, ruwe<1.4": (R < 0.1) & (d_pc < 200) & ruwe_ok,
        "S4 R<0.1, d<100pc": (R < 0.1) & (d_pc < 100),
        "S5 R<0.1, d<250pc": (R < 0.1) & (d_pc < 250),
    }
    out = []
    for name, sel in selections.items():
        for lo, hi in BINS_KAU:
            m = sel & (s_au >= 1000 * lo) & (s_au < 1000 * hi)
            r = summarize(eta[m], b[m], tab, f"{name} | s {lo}-{hi} kau", d=d_pc[m], sd=sd[m])
            out.append(r)
            print(r["label"], r["N"], r.get("frac_eta>1.0"), r.get("thermal999_g-1.0_f1.0:tail_ratio_u>1.2"), flush=True)
    res["catalog_bins"] = out

    with open(out_path, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
