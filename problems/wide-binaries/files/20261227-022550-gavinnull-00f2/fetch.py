"""Fetch DR4 radial velocities for the stars of sample P (independent of the record's obtain.py).

usage: python -I fetch.py SAMPLE_CSV OUTDIR
Writes OUTDIR/nb.csv (dr3_neighbourhood rows) and OUTDIR/rv.csv (gaiadr4.gaia_source RVs).
"""
import csv, io, sys, time, urllib.parse, urllib.request

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def query(adql):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL",
                                   "FORMAT": "csv", "QUERY": adql}).encode()
    for attempt in range(3):
        try:
            with urllib.request.urlopen(TAP, data=data, timeout=300) as f:
                return list(csv.DictReader(io.StringIO(f.read().decode())))
        except Exception as e:  # retry transient failures
            print("retry", attempt, e, file=sys.stderr)
            time.sleep(10)
    raise RuntimeError("query failed")


def chunks(xs, n=500):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


def main(sample, out):
    ids = []
    for r in csv.DictReader(open(sample, newline="")):
        ids += [r["source_id1"], r["source_id2"]]
    ids = sorted(set(ids), key=int)
    print(len(ids), "DR3 ids", file=sys.stderr)
    nb = []
    for c in chunks(ids):
        nb += query("SELECT source_id, dr3_source_id, angular_distance, magnitude_difference, "
                    "probable_match FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN (%s)" % ",".join(c))
    w = csv.DictWriter(open(out + "/nb.csv", "w", newline=""), fieldnames=list(nb[0]))
    w.writeheader(); w.writerows(nb)
    dr4 = sorted({r["source_id"] for r in nb}, key=int)
    rv = []
    for c in chunks(dr4):
        rv += query("SELECT source_id, radial_velocity, radial_velocity_error, radial_velocity_origin "
                    "FROM gaiadr4.gaia_source WHERE source_id IN (%s)" % ",".join(c))
    w = csv.DictWriter(open(out + "/rv.csv", "w", newline=""), fieldnames=list(rv[0]))
    w.writeheader(); w.writerows(rv)
    print(len(nb), "neighbour rows;", len(rv), "DR4 rows", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
