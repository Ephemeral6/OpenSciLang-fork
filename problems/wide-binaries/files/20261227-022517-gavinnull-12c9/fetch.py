"""Independent DR4 retrieval for the 9524 EDR3 sources of the wide-high-acc sample.
Writes cone.csv (positional match around DR3 positions propagated to J2017.5),
neigh.csv (official dr3_neighbourhood rows), agis.csv, nss_*.csv."""
import csv, math, sys, time, tap

src = list(csv.DictReader(open("sources.csv")))
OUT = sys.argv[1] if len(sys.argv) > 1 else "."
DT = 1.5  # J2016.0 -> J2017.5

def write(name, rows):
    if not rows:
        print(name, 0); return
    with open("%s/%s.csv" % (OUT, name), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(name, len(rows), flush=True)

def retry(fn, *a):
    for k in range(4):
        try:
            return fn(*a)
        except Exception as e:
            print("retry", k, str(e)[-300:], flush=True); time.sleep(20)
    raise SystemExit("failed")

# A. positional cone match, rigorous propagation on the unit sphere (tangent-plane velocity)
up = []
for s in src:
    ra, de = math.radians(float(s["ra"])), math.radians(float(s["dec"]))
    pa, pd = float(s["pmra"]), float(s["pmdec"])
    p = (math.cos(de)*math.cos(ra), math.cos(de)*math.sin(ra), math.sin(de))
    e = (-math.sin(ra), math.cos(ra), 0.0)
    n = (-math.sin(de)*math.cos(ra), -math.sin(de)*math.sin(ra), math.cos(de))
    k = math.radians(DT/3.6e6)
    v = [p[i] + k*(pa*e[i] + pd*n[i]) for i in range(3)]
    norm = math.sqrt(sum(x*x for x in v))
    ra2 = math.degrees(math.atan2(v[1], v[0])) % 360.0
    de2 = math.degrees(math.asin(v[2]/norm))
    up.append((s["sid"], "%.12f" % ra2, "%.12f" % de2))
cone = []
COLS = ("g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, "
        "g.astrometry_origin, g.unreliable_astrometry, g.ruwe, g.ipd_frac_multi_peak")
for i in range(0, len(up), 2000):
    blob = tap.votable("t", [("sid", "long"), ("ra", "double"), ("dec", "double")], up[i:i+2000])
    q = ("SELECT u.sid AS dr3_id, u.ra AS ra_p, u.dec AS dec_p, %s, "
         "DISTANCE(POINT(u.ra,u.dec),POINT(g.ra,g.dec))*3600000 AS d_mas "
         "FROM tap_upload.t AS u JOIN gaiadr4.gaia_source AS g "
         "ON 1=CONTAINS(POINT(u.ra,u.dec),CIRCLE(g.ra,g.dec,%.10f))" % (COLS, 1.0/3600))
    cone += retry(tap.query, q, ("t", blob))
write("cone", cone)

# B. official neighbourhood rows
ids = [s["sid"] for s in src]
neigh = []
for i in range(0, len(ids), 500):
    q = "SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN (%s)" % ",".join(ids[i:i+500])
    neigh += retry(tap.query, q)
write("neigh", neigh)

new = sorted({r["source_id"] for r in cone} | {r["source_id"] for r in neigh})
def by_ids(table, cols, name):
    rows = []
    for i in range(0, len(new), 500):
        q = "SELECT %s FROM gaiadr4.%s WHERE source_id IN (%s)" % (cols, table, ",".join(new[i:i+500]))
        rows += retry(tap.query, q)
    write(name, rows)
# gaia_source for neighbourhood-only ids
by_ids("gaia_source", COLS.replace("g.", ""), "gsrc")
by_ids("all_source_astrometry", "source_id, solution_id, astro_pipeline, in_gaia_source, ra, dec, pmra, pmdec, parallax", "agis")
for t in ("nss_acceleration_astro", "nss_two_body_orbit", "nss_multiple_orbits"):
    by_ids(t, "source_id, solution_id, solution_type, ra, dec, pmra, pmdec, parallax", t)
