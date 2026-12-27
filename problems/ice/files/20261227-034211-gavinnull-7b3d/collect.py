"""Summarise the chains of one or more rounds: python collect.py JOBS.txt DIR [JOBS.txt DIR ...]

One line per chain: kind, start, seed, kT, final energy, ice core, steps,
improving moves by type (surface/loop/turn/shake). Then the best final energy of each kind.
The energy of the adjusted start is not printed, because those structures are not attached."""
import re, sys

MOVES = "surface loop turn shake".split()
rows = []
for jobs, d in zip(sys.argv[1::2], sys.argv[2::2]):
    for line in open(jobs):
        kind, start, seed, kt, core = line.split()
        log = open(f"{d}/{kind}-{seed}.log").read()
        f = re.search(r"done steps=(\d+).*final E=(\S+) maxg=(\S+) core=(\d+)", log)
        imp = [0, 0, 0, 0]
        for m in re.finditer(r"best E=\S+ move=(\d)", log):
            imp[int(m.group(1))] += 1
        rows.append((d, kind, start, seed, kt,
                     float(f.group(2)) if f else None, int(f.group(4)) if f else None, int(f.group(1)) if f else None, imp))
print(f"{'round':6} {'kind':6} {'start':24} {'seed':>4} {'kT':>4} {'E final':>11} {'core':>4} {'steps':>6} improving s/l/t/sh")
for d, kind, start, seed, kt, e1, c1, st, imp in rows:
    e1s = f"{e1:11.4f}" if e1 is not None else "          -"
    print(f"{d:6} {kind:6} {start:24} {seed:>4} {kt:>4} {e1s} {c1 if c1 is not None else '-':>4} {st if st else '-':>6} {'/'.join(map(str, imp))}")
for kind in ("ice", "noice"):
    ok = [r for r in rows if r[1] == kind and r[5] is not None and ((r[6] >= 10) == (kind == "ice"))]
    if ok:
        b = min(ok, key=lambda r: r[5])
        print(f"best {kind}: {b[5]:.4f} core {b[6]} ({b[0]}/{kind}-{b[3]}, start {b[2]})")
