"""Make two perturbed copies of qsl-sharp/models.csv for negative controls of solve.py.
GavinNull with Claude Opus 5.5, CC BY 4.0.  Usage: python tamper_models.py models.csv outdir
"""
import csv
import sys

rows = list(csv.reader(open(sys.argv[1], encoding="utf-8")))


def find(k, s, t):
    for n, r in enumerate(rows[1:], 1):
        if (int(r[0]), int(r[1]), int(r[2])) == (k, s, t):
            return n


# A: raise target (1,2)=index 3 by 1e-14, lower interior (7,11)=25 by the same (g=0, s=+1)
A = [r[:] for r in rows]
a, b = find(0, 1, 3), find(0, 1, 25)
A[a][5] = str(int(A[a][5]) + 10**30)
A[b][5] = str(int(A[b][5]) - 10**30)
# B: flip the face sign of bond index 0 (g=0, s=+1)
B = [r[:] for r in rows]
c = find(0, 1, 0)
B[c][6] = str(-int(B[c][6]))
for name, R in (("tamperA.csv", A), ("tamperB.csv", B)):
    with open(sys.argv[2] + "/" + name, "w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(R)
print(rows[a], A[a], rows[c], B[c])
