"""Re-evaluate only languages whose eligible complete sample grows under the relaxed code filter."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv
import sys

from tables import read, write
from localstudy import ROOT, load, counts, run_case
from certify import certify
from dual import search
from stars import strengthen


def run_relaxed(archive, exe, directory):
    changed = [int(r["language"]) for r in read(ROOT/"color-grid-coupling", "cohorts.csv")
               if int(r["relaxed_complete"]) >= 10 and r["complete"] != r["relaxed_complete"]]
    results = []
    for i, name, x in load(archive, changed, True):
        b, o = counts(x)
        for mode in ("S1B", "M1B"):
            strong = mode == "M1B"
            solver, steps = (strengthen, 400) if strong else (search, 180)
            cert, trace, dims = solver(x, mode, epochs=7, steps=steps)
            l, size = certify(x, mode, cert, strong)
            assert dims == size
            with ThreadPoolExecutor(2) as pool:
                jobs = [pool.submit(run_case, exe.resolve(), x, mode, i*100+j, 160) for j in range(4)]
                vals = [job.result()[0][-1] for job in jobs]
            assert l <= min(vals) <= o
            results.append(dict(language=i, name=name, rule=mode, n=len(x), base=b,
                                observed=o, lower=l, upper=min(vals), run0=vals[0],
                                run1=vals[1], run2=vals[2], run3=vals[3]))
            print(i, mode, l, min(vals), flush=True)
    write(directory, "revised.csv", results)


def summary(directory):
    table = {(r["language"], r["rule"]):r for r in read(directory, "bounds.csv")}
    for relaxed in [False, True]:
        if relaxed:
            for r in read(directory, "revised.csv"):
                table[r["language"], r["rule"]] = r
        for tag, key in [("S1B", "upper"), ("M1B", "lower")]:
            vals = [r for (_, k), r in table.items() if k == tag]
            n, b, o, v = [sum(int(r[t]) for r in vals) for t in ("n", "base", "observed", key)]
            omit = [(o-v-int(r["observed"])+int(r[key])) /
                    (o-b-int(r["observed"])+int(r["base"])) for r in vals]
            print(relaxed, tag, key, len(vals), n, b, o, v, (o-v)/(o-b), min(omit), max(omit))


if __name__ == "__main__":
    if len(sys.argv)==4:
        run_relaxed(*map(Path,sys.argv[1:]))
    summary(Path(sys.argv[-1]))
