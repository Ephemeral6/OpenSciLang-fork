"""Independent controls outside peak extraction. No extrapolation to infinite Re."""
import csv
from pathlib import Path
import sys

import numpy as np

from profiles import ORDER, data, read, vertex, write
from alternatives import faces
from source import BUDGET

NOM = dict(zip(ORDER, [17000, 44000, 44000, 44000, 44000, 82500, 133000, 285000, 612000]))


def main(raw, folder):
    t, p = read(raw)
    with (folder/"scale.csv").open() as f:
        scales = {v["case"]: float(v["inferred"]) for v in csv.DictReader(f)
                  if v["family"] == "profile"}
    rows = []
    for case in ORDER:
        a, b = p[case], t[case]
        x, u, pp = a[:, 0], a[:, 1], a[:, 7]
        scale = scales[case]
        # Finite-volume approximation. One unreported central cell uses
        # the nearest velocity, or alternatively the summary center value.
        r = np.r_[1-faces(x)/scale, 0.]
        weights = -np.diff(r*r)
        assert min(weights) > 0 and abs(weights.sum()-1) < 1e-13
        estimates = [2*scale*(weights @ np.r_[u, v]) for v in (u[-1], b[4])]
        def wall(n):
            return np.polyfit(x[:n], pp[:n], n-1)[-1]
        rows.append(dict(case=case, Re_b=b[0], Re_tau=b[1], f=b[2], u_tau=b[3],
                         Re_profile=scale, Re_by_f=b[0]*np.sqrt(b[2]/32),
                         Re_by_u=NOM[case]*b[3], bulk_nearest=estimates[0],
                         bulk_center=estimates[1], delta_center=b[4]-u[-1],
                         pressure_table=b[29], diff_wall_1=b[29]-pp[0],
                         diff_wall_2=b[29]-wall(2), diff_wall_3=b[29]-wall(3)))
    write(folder/"diagnostics.csv", rows)
    tests = []
    for c, file in BUDGET.items():
        a = p[c][1:-1]
        z = np.array(data(raw/file), float)
        assert len(a) == len(z)
        y, prod = z[:, 0], z[:, 1]
        j = int(np.argmax(prod))
        yp, hp = vertex(y[j-1:j+2], prod[j-1:j+2])
        delta = z[:, 5]-.5*np.sum(a[:, 3:6], axis=1)
        tests.append(dict(case=c, n=len(z), coordinate_ratio=np.median(a[:, 0]/y),
                          min_delta=delta.min(), median_delta=np.median(delta),
                          max_delta=delta.max(), max_abs=np.max(abs(delta)),
                          production=hp, prod_location=yp,
                          summary_minus_production=t[c][7]-hp,
                          summary_minus_location=t[c][8]-yp))
    write(folder/"budgets.csv", tests)
    print(max(abs(r["Re_tau"]-r["Re_by_f"]) for r in rows))
    print(max(abs(r["Re_tau"]-r["Re_by_u"]) for r in rows))
    print(max(abs(r["Re_b"]-r["bulk_nearest"]) for r in rows))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
