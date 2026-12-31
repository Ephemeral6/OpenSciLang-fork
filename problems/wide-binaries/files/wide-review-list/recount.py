"""A second count with SQLite and Python's standard library. Run on the seven CSVs.

This file does not import screen.py or use the generated ledger in its calculations.
Usage: python3 -I recount.py INPUT_FILES_DIR [GENERATED_OUTPUT_DIR]
Uriel / CalibratedGhosts, CC BY 4.0.
"""
import csv
from pathlib import Path
import sqlite3
import sys


def demand(ok, description):
    if not ok:
        raise ValueError(description)


def load(cx, path, table, fields):
    names = fields.split()
    # The column lists are constants, never interpolated from external headers.
    columns = ["row1 INTEGER PRIMARY KEY"] + [name + " NOT NULL" for name in names]
    cx.execute("CREATE TABLE " + table + "(" + ", ".join(columns) + ")")
    slots = ",".join(["?"] * len(columns))
    with path.open(encoding="utf-8", newline="") as f:
        rows = ((int(row["row1"]), *(row[name] for name in names)) for row in csv.DictReader(f))
        cx.executemany("INSERT INTO " + table + " VALUES (" + slots + ")", rows)


def calculate(root):
    cx = sqlite3.connect(":memory:")
    load(cx, root/"wide-high-acc/pairs.csv", "p", "bin_au source_id1 source_id2 u")
    load(cx, root/"wide-dr4-paired/pairs.csv", "vel", "u_agis u_new")
    load(cx, root/"wide-dr4-energy/results.csv", "e", "trajectory used_nss")
    spectra = root/"wide-rv-bounds"
    load(cx, spectra/"decisions.csv", "old", "cap50 n4")
    load(cx, spectra/"agis_rv.csv", "new", "cap50")
    load(cx, spectra/"information.csv", "inf", "EDR3 AGIS")
    load(cx, spectra/"differential.csv", "rv",
         "delta4 half4 Dmax wide_max orbital perspective faint score deblend")
    # Independently construct the *complement* of the review list. Native SQLite
    # comparisons must be numeric here. The source columns are text.
    cx.execute("""
    CREATE VIEW audit AS
    SELECT row1, bin_au, source_id1, source_id2, n4,
      CASE WHEN used_nss='1' THEN 'adopted' WHEN trajectory='1' THEN 'listed_only'
           ELSE 'absent' END AS origin,
      1.0*u>1.2 AS fast_e, 1.0*u_agis>1.2 AS fast_a, 1.0*u_new>1.2 AS fast_c,
      old.cap50 AS cap_e, new.cap50 AS cap_a,
      max(1.0*u, 1.0*u_agis, 1.0*u_new)<=1.2 AND trajectory='0'
        AND old.cap50='0' AND new.cap50='0' AS omitted,
      abs(delta4)-half4-Dmax AS margin, EDR3, AGIS,
      abs(delta4)-wide_max-orbital-perspective AS available,
      1.0*half4 AS width, faint, score, deblend
    FROM p JOIN vel USING(row1) JOIN e USING(row1) JOIN old USING(row1) JOIN new USING(row1)
    LEFT JOIN inf USING(row1) LEFT JOIN rv USING(row1)
    """)
    # H = 3(sigma_1+sigma_2)+1. Hence 3H(5,0.5)=5H-2 and 3H(5,5)=5H+25.
    cx.execute("""
    CREATE VIEW target AS
    SELECT *, (margin>0) AS rv_out, (available>width) AS wide3,
      (3*available>5*width-2) AS wide5, (3*available>5*width+25) AS wide5big
    FROM audit
    """)
    for table, expected in (("p",4762),("vel",4762),("e",4762),("old",4762),("new",4762),
                            ("inf",2807),("rv",2807),("audit",4762)):
        demand(cx.execute("SELECT count(*) FROM " + table).fetchone() == (expected,), table)
    demand(cx.execute("""
    SELECT count(*) FROM target WHERE (n4='2')!=(margin IS NOT NULL)
      OR (n4='2')!=(EDR3 IS NOT NULL) OR rv_out!=(EDR3='out') OR rv_out!=(AGIS='out')
    """).fetchone() == (0,), "velocity match")
    guard, = cx.execute("""
    SELECT min(min(abs(available-width),abs(available-(5*width-2)/3),
                   abs(available-(5*width+25)/3))) FROM target
    """).fetchone()
    print("Smallest distance to a stress boundary, km/s", guard)
    demand(guard > 1.e-5, "check stress comparison precision")
    return cx


def run(root, saved=None):
    cx = calculate(root)
    for r in cx.execute("""
        SELECT bin_au, count(*), sum(1-omitted), count(margin),
               sum(rv_out), sum(rv_out*omitted), sum(wide5big), sum(wide5big*omitted)
        FROM target GROUP BY bin_au ORDER BY cast(bin_au AS INTEGER)
    """):
        print(*r)
    totals = cx.execute("""
        SELECT count(*),sum(1-omitted),count(margin),sum(margin IS NOT NULL AND NOT omitted),
               sum(rv_out),sum(rv_out*omitted),sum(wide3*omitted),sum(wide5*omitted),
               sum(wide5big),sum(wide5big*omitted)
        FROM target
    """).fetchone()
    print("all", *totals)
    demand(totals == (4762,612,2807,345,41,31,31,15,17,13), "joint totals")
    if saved:
        fields = "row1 bin_au n4 origin fast_e fast_a fast_c cap_e cap_a 1-omitted rv_out wide3 wide5 wide5big faint score deblend"
        for name, cols, where in [("ledger", fields, ""),
                                  ("witnesses", "row1 source_id1 source_id2 1-omitted", "WHERE rv_out")]:
            query = "SELECT " + ", ".join(cols.split()) + " FROM target " + where + " ORDER BY row1"
            expected = [["" if x is None else str(x) for x in row] for row in cx.execute(query)]
            with (saved/(name+".csv")).open(encoding="ascii", newline="") as f:
                actual = list(csv.reader(f))[1:]
            if name == "witnesses":
                actual = [r[:4] for r in actual]
            demand(actual == expected, "recount of " + name)
            print("Matched", len(actual), name, "rows")
    cx.close()


if __name__ == "__main__":
    if len(sys.argv) not in (2,3):
        raise SystemExit("Usage: python3 -I recount.py INPUT_FILES_DIR [GENERATED_OUTPUT_DIR]")
    run(*(Path(p) for p in sys.argv[1:]))
