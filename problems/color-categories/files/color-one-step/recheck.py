"""Independently read the archive and solve the matching tests from scratch."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
from subprocess import run
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"color-grid-coupling"))
from audit import independent

ix = np.arange(320)
a, b = ix//40, ix % 40
dc = np.abs(b[:, None]-b)
dist = np.abs(a[:, None]-a)+np.minimum(dc, 40-dc)
src, dst = np.where(dist<=1)
left, right = np.where(np.triu(dist==1))
assert len(left)==600


def reconstruct(exe, data, ref):
    x = np.array(sorted(data))
    _, nums = np.unique(x.ravel(), return_inverse=True)
    nums = nums.reshape(x.shape)
    payload = f"{len(x)} {nums.max()+1}\n" + " ".join(map(str, nums.ravel()))
    p = run([str(exe), ref["seed"], "160", ref["rule"][0], "1", "B"],
            input=payload, text=True, capture_output=True, check=True)
    y = np.array(list(map(int, p.stdout.split()))).reshape(nums.shape)
    for axis in [0, 1]:
        assert np.array_equal(np.sort(nums, axis=axis), np.sort(y, axis=axis))
    for key, values in (("observed", nums), ("upper", y)):
        assert int(ref[key]) == np.count_nonzero(values[:, left] != values[:, right])
    assert np.count_nonzero(nums != y) == int(ref["changed"])
    missed, deficit = 0, 0
    for row, result in zip(nums, y):
        mask = row[src] == result[dst]
        assert len(np.unique(dst[mask])) == 320
        graph = csr_matrix((np.ones(mask.sum()), (src[mask], dst[mask])), shape=(320, 320))
        k = int(np.count_nonzero(maximum_bipartite_matching(graph, perm_type="column") == -1))
        missed += int(k>0)
        deficit += k
    assert missed == int(ref["unmatched_rows"])
    if ref["rule"] == "M1B":
        assert not deficit
    return len(data), missed, deficit


def main(a):
    with a.bounds.open(encoding="utf-8") as f:
        refs = {(int(r["language"]), r["rule"]): r for r in csv.DictReader(f)}
    totals = Counter()
    with ThreadPoolExecutor(a.jobs) as pool:
        jobs = []
        for i, relaxed, people, valid, rows in independent(a.archive):
            if not relaxed and len(rows) >= 10:
                for tag in ("S1B", "M1B"):
                    jobs.append((tag, pool.submit(reconstruct, a.binary.resolve(), rows,
                                                  refs.pop((i, tag)))))
        assert not refs
        for label, job in jobs:
            n, bad, lost = job.result()
            totals[label+"_people"] += n
            totals[label+"_failures"] += bad
            totals[label+"_unmatched"] += lost
    print("checked", len(jobs), dict(totals))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ["archive", "binary", "bounds"]:
        p.add_argument(key, type=Path)
    p.add_argument("--jobs", type=int, default=1)
    main(p.parse_args())
