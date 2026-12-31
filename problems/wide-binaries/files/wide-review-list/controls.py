"""Known answers, exhaustive small tables and damaged-input tests of screen.py.

Uses only the adjacent screen.py and seven CSV inputs. Python 3.10+.
Uriel / CalibratedGhosts, CC BY 4.0.
"""
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

api = runpy.run_path(str(Path(__file__).with_name("screen.py")))


def expect(condition, message):
    if not condition:
        raise AssertionError(message)


def refusal(f, message):
    try:
        f()
    except ValueError as error:
        expect(message in str(error), "wrong failure for " + message)
    else:
        raise AssertionError("did not detect " + message)


def small():
    gap = api["gap"]
    for v, correct in [("5",1),("-5",1),("3",-1),("-3",-1)]:
        g, allowance = gap(dict(delta4=v, half4="3", Dmax="1"))
        expect(g == correct and allowance < 1, "absolute difference or sign")
    for v in ("4","4.000000001"):
        refusal(lambda: gap(dict(delta4=v, half4="3", Dmax="1")), "print precision")
    # Tables with a known positive. Enumerate every binary filling of the missing cells.
    checked = 0
    for size in range(1, 6):
        for cut in range(size+1):
            for xs in product((0,1,""), repeat=size):
                if 1 not in xs:
                    continue
                rows = [dict(out=x) for x in xs]
                actual = api["tally"](rows[:cut],rows[cut:])
                possible = []
                for fill in product((0,1), repeat=xs.count("")):
                    vals = iter(fill)
                    z = [x if x != "" else next(vals) for x in xs]
                    possible.append(Fraction(sum(z[cut:]),sum(z)))
                expect(min(possible) == Fraction(actual["min_missed"]), "lower endpoint")
                expect(max(possible) == Fraction(actual["max_missed"]), "upper endpoint")
                checked += 1
    print("Gap controls passed. Exhaustive bounds on", checked, "small lists.")


def damaged(root):
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        paths = api["INPUTS"]
        for rel in paths:
            (tmp/rel).parent.mkdir(parents=True,exist_ok=True)
            (tmp/rel).write_bytes((root/rel).read_bytes())
        api["integrate"](tmp)
        def corrupt(which, kind, expected):
            path = tmp / paths[which]
            data = path.read_bytes()
            lines = data.decode("ascii").splitlines()
            if kind == "duplicate":
                lines.append(lines[1])
            elif kind == "omit":
                lines.pop()
            else:
                fields, row = lines[0].split(","), lines[1].split(",")
                j = fields.index(kind)
                if kind == "source_id2":
                    row[j] = row[fields.index("source_id1")]
                elif kind == "bin_au":
                    row[j] = "bad"
                else:
                    row[j] = str(1-int(row[j]))
                lines[1] = ",".join(row)
            path.write_text("\n".join(lines)+"\n", encoding="ascii")
            refusal(lambda: api["integrate"](tmp), expected)
            path.write_bytes(data)
            print("Rejected", kind, "in", paths[which])
        corrupt(0, "source_id2", "source reuse")
        corrupt(1, "duplicate", "duplicate")
        corrupt(2, "omit", "full keys")
        corrupt(3, "bin_au", "bins")
        corrupt(5, "omit", "RV keys")
        corrupt(5, "beyond3", "difference flag")
        corrupt(6, "AGIS_cap50_delta", "increment")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -I controls.py INPUT_FILES_DIR")
    small()
    damaged(Path(sys.argv[1]))
