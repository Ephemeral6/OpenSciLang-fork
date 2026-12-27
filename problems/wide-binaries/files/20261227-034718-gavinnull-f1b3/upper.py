"""Upper side of the control bracket: for excluded control pairs, check rigorously that the
float minimiser is an admissible witness once the threshold is raised to 1.01*Lmin.
usage: python upper.py input.tsv model:row1 [model:row1 ...]"""
import csv
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve import Pair, IPair, I  # noqa: E402

pick = set(tuple(x.split(":")) for x in sys.argv[2:])
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if (r["model"], r["row1"]) not in pick:
        continue
    pair, ipair = Pair(r), IPair(r)
    Lmin, w = pair.search()
    for f in (0.99, 1.01):
        ipair.LAM = I(Fraction(Lmin * f))
        ok, cost, L, g = ipair.check_witness(w)
        print(r["model"], r["row1"], f"Lfloat={Lmin:.6f}", f"lambda={f}*Lmin",
              "witness accepted:", ok, f"cost={cost:.9f} L={L:.6f} MG=" + ",".join(f"{x:.2f}" for x in g), flush=True)
