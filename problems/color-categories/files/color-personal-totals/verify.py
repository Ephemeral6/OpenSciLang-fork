"""Independent archive reader and comparison in the original code alphabet."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"color-grid-coupling"))
from audit import independent
from collect import read


def redo(binary, item, raw):
    labels = sorted(set().union(*map(set, raw)))
    code = {t: j for j, t in enumerate(labels)}
    original = sorted(raw)
    buf = "\n".join(" ".join(str(code[t]) for t in r) for r in original)
    proc = subprocess.run([str(binary), item["seed"], item["rounds"], "3"],
                          input=f"{len(raw)} {len(labels)}\n"+buf,
                          capture_output=True, text=True, check=True)
    transformed = [[labels[int(t)] for t in row.split()] for row in proc.stdout.splitlines()]
    assert len(original) == len(transformed) and all(len(r) == 320 for r in transformed)
    for a, b in zip(original, transformed):
        assert sorted(a) == sorted(b)
    for a, b in zip(zip(*original), zip(*transformed)):
        assert sorted(a) == sorted(b)

    def changes(row):
        return (sum(row[j] != row[j-40] for j in range(40, 320)) +
                sum(row[j] != row[j-1 if j % 40 else j+39] for j in range(320)))
    assert sum(map(changes, original)) == int(item["observed"])
    assert sum(map(changes, transformed)) == int(item["upper"])
    return len(raw)


if __name__ == "__main__":
    archive, binary, d = map(Path, sys.argv[1:])
    refs = [{int(r["language"]): r for r in read(d/name)}
            for name in ["summary.csv", "sensitivity.csv"]]
    with ThreadPoolExecutor(3) as pool:
        jobs = [pool.submit(redo, binary.resolve(), refs[relaxed].pop(i), raw)
                for i, relaxed, _, _, raw in independent(archive) if len(raw) >= 10]
        counts = [j.result() for j in jobs]
    assert not any(refs)
    print("Verified charts, respondent rows, chip columns", len(jobs), sum(counts), 320*len(jobs))
