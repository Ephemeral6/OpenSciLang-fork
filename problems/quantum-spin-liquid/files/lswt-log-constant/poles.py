"""Cross-check the rational-tail functional on monomial moments."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import csv
import sys


def coefficient(power, index):
    # Constant term of t^index ((1-t)/t)^power / sqrt(1-t)
    return sum((-1)**(power-j)*comb(power, j)*F(comb(2*(j-index), j-index), 4**(j-index))
               for j in range(max(0, index), power+1))


def finite(a, b, h):
    out = F(0)
    for i in range(min(a, b)+1+h):
        d = F(comb(2*i, i), 4**i)
        weight = d if h == 0 else d/(2*i-1)
        out += weight*coefficient(a, i-h)*coefficient(b, i-h)
    return out


def run(prior, out, degree):
    sys.path.insert(0, str(prior.resolve()))
    from moments import gram   # earlier partial-fraction algorithm
    checks = []
    for x in range(degree+1):
        for y in range(x, degree+1):
            for h in (0, 1):
                a = finite(x, y, h)
                left = 8*gram(degree+2, x, y, h)[1]
                right = 8*gram(degree+11, x, y, h)[1]
                assert a == left == right, (x, y, h, a, left, right)
                if x == y == 0:
                    assert a == [1, F(1, 4)][h]
                checks.append(dict(i=x, j=y, strip=h, coefficient=a,
                                   pole_value=left, shifted_value=right))
    out.mkdir(exist_ok=True, parents=True)
    with (out/"poles.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(checks[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(checks)
    print("rational pairs", len(checks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    run(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))
