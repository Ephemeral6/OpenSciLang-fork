"""Fetch EDR3 and DR4 rows for the fixed 9524-star member list via the public Gaia TAP (async).
Usage: python -I fetch.py pairs.csv outdir
Writes edr3.csv, nbr.csv (gaiadr4.dr3_neighbourhood by dr3_source_id), dr4.csv (all_source_astrometry).
"""
import csv, sys, time, urllib.parse, urllib.request
from pathlib import Path

TAP = "https://gea.esac.esa.int/tap-server/tap/async"


def run(sql, out):
    if out.exists():
        return out.read_text("utf8")
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "MAXREC": "200000", "PHASE": "RUN", "QUERY": sql}).encode()
    req = urllib.request.Request(TAP, data=body)

    class NoRedir(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *a, **k):
            return None
    op = urllib.request.build_opener(NoRedir)
    try:
        r = op.open(req, timeout=120)
        loc = r.headers["Location"]
    except urllib.error.HTTPError as e:
        if e.code in (301, 302, 303):
            loc = e.headers["Location"]
        else:
            raise
    print("job", loc, flush=True)
    for i in range(200):
        time.sleep(min(4 + 2 * i, 30))
        ph = urllib.request.urlopen(loc + "/phase", timeout=60).read().decode().strip()
        if ph == "COMPLETED":
            txt = urllib.request.urlopen(loc + "/results/result", timeout=300).read().decode("utf8")
            out.write_text(txt, "utf8")
            return txt
        if ph in ("ERROR", "ABORTED"):
            raise RuntimeError(urllib.request.urlopen(loc + "/error", timeout=60).read()[:500])
    raise TimeoutError(loc)


def main():
    pairs, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    with pairs.open() as f:
        ids = sorted({int(r[k]) for r in csv.DictReader(f) for k in ("source_id1", "source_id2")})
    assert len(ids) == 9524, len(ids)
    lst = ",".join(map(str, ids))
    run("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,"
        "parallax_pmra_corr,parallax_pmdec_corr,pmra_pmdec_corr,phot_g_mean_mag,"
        "phot_g_mean_flux_over_error,astrometric_params_solved,ruwe "
        f"FROM gaiaedr3.gaia_source WHERE source_id IN ({lst})", outdir / "edr3.csv")
    nb = run("SELECT dr3_source_id,source_id,angular_distance,magnitude_difference,"
             "proper_motion_propagation,probable_match "
             f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({lst})", outdir / "nbr.csv")
    new = sorted({int(r["source_id"]) for r in csv.DictReader(nb.splitlines())})
    print("candidates", len(new), flush=True)
    run("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,"
        "parallax_pmra_corr,parallax_pmdec_corr,pmra_pmdec_corr,astrometric_params,astro_pipeline,"
        "ruwe,ipd_frac_multi_peak "
        f"FROM gaiadr4.all_source_astrometry WHERE source_id IN ({','.join(map(str, new))})",
        outdir / "dr4.csv")


if __name__ == "__main__":
    main()
