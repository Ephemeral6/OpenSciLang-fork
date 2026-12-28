"""Sensitivity checks for Galactic velocity V and the simulated orbit."""
import csv
import itertools
from pathlib import Path
import sys

import numpy as np

from compare import inverse
from space import AB, PROX, GAL, basis, B1, B1ERR, GM, K, MAS, PC, T2, T2ERR, TAU, observed, star, write

N = 100000
REPS = 8
SEED = 172569


def fixed_box(q, i):
    # Bound V on a rectangular q-error region. For fixed directions
    # the extremum occurs at a corner of (parallax, pmRA, pmDec, RV).
    table = T2[i:i+6]
    err = T2ERR[i:i+6]*q
    x = np.tile(table, (16, 1))
    x[:, 2:] += err[2:]*np.array(list(itertools.product([-1, 1], repeat=4)))
    _, v = star(x, 1. if i else 0.)
    # Bound angular changes of each unit vector by |da|+|dd|, with
    # allowance for the declination dependence of the RA correction.
    assert abs(table[1])+err[1] < np.deg2rad(65)
    # |d(sec d)/dd| < 6 throughout this range.
    angle = err[0]+err[1]*(1+6*460*MAS)
    delta = angle*(max(abs(x[:, 5]))+K*(max(abs(x[:, 3]))+max(abs(x[:, 4])))/min(x[:, 2]))
    return min(v[:, 1])-delta-1e-10, max(v[:, 1])+delta+1e-10


def vboxes():
    rows = []
    for q in (1, 2, 3, 4, 5):
        a, b = fixed_box(q, 0)
        c, d = fixed_box(q, 6)
        rows.append(dict(q=q, A_min=a, A_max=b, P_min=c, P_max=d,
                         V_min=c-b, V_max=d-a))
    return rows


def samples(s):
    # In the cyclic frame used to convert C.1. V in the output is still Galactic.
    x = s[:, [1, 2, 0]]
    v = s[:, [4, 5, 3]]/K
    mu = s[:, 6]*GM
    d = np.linalg.norm(x, axis=1)
    v2 = (v*v).sum(1)
    dot = (x*v).sum(1)
    ok = v2*d < 2*mu
    d, v2, mu, dot, x, v = (y[ok] for y in (d, v2, mu, dot, x, v))
    a = d/(2-d*v2/mu)
    h = np.cross(x, v)
    j = np.linalg.norm(h, axis=1)
    ecc = np.cross(v, h)/mu[:, None]-x/d[:, None]
    e = np.linalg.norm(ecc, axis=1)
    E = np.arctan2(dot/np.sqrt(a*mu), 1-d/a) % TAU
    P = TAU*np.sqrt(a**3/mu)
    node = np.cross([0, 0, 1], h)
    i = np.arccos(h[:, 2]/j)
    l = np.arctan2(node[:, 1], node[:, 0]) % TAU
    w = np.arctan2((np.cross(node, ecc)*h).sum(1)/j, (node*ecc).sum(1)) % TAU
    nu = np.arctan2(j*dot, j*j-d*mu) % TAU
    A = np.array(basis(*((AB+PROX)/2)))[1:] @ GAL.T
    sep = np.linalg.norm(s[ok, :3] @ A.T, axis=1)
    vt = np.linalg.norm(s[ok, 3:6] @ A.T, axis=1)
    ratio = vt/(K*np.sqrt(mu/sep))
    return dict(u=ratio, s_kau=sep, vsky_kms=vt, V_kms=s[:, 4], dot_pc_kms=dot*K/PC, a_au=a*1000, e=e,
                peri_au=a*(1-e)*1000, apo_au=a*(1+e)*1000, P_yr=P*1000,
                T_kyr=P*(1-(E-e*np.sin(E))/TAU), nu_deg=np.rad2deg(nu),
                E_deg=np.rad2deg(E), inc_deg=np.rad2deg(i), node_deg=np.rad2deg(l),
                arg_deg=np.rad2deg(w), speed_kms=np.sqrt(v2)*K)


def simulate(source, out):
    r, v, m, _ = inverse(source)
    c1pos = np.r_[r[[2, 0, 1]], v[[2, 0, 1]]*[1, -1, 1], m]
    with source.open() as f:
        targets = {p["axis"]: tuple(float(p[k]) for k in ("dashed_lo", "dashed_hi"))
                   for p in csv.DictReader(f) if p["axis"] != "Nu_label_deg"}
    assert len(targets) == 9
    rows = []
    for rep in range(REPS):
        rng = np.random.default_rng([SEED, rep])
        z = rng.standard_normal((N, 7))
        table = T2+T2ERR*rng.standard_normal((N, 13))
        for name, state in [("B1", B1+B1ERR*z), ("C1_absV", c1pos+B1ERR*z),
                            ("T2", observed(table))]:
            ref = samples(state)
            other = state.copy()
            other[:, 4] *= -1
            paired = samples(other)
            for k in ("speed_kms", "P_yr", "a_au"):
                assert np.array_equal(ref[k], paired[k])
            for sign, vals in [("as_positive_center", ref), ("V_reversed", paired)]:
                for key, values in vals.items():
                    a, b, c = np.quantile(values, [.16, .50, .84])
                    rows.append(dict(rep=rep, model=name, orientation=sign, key=key, drawn=N,
                                     used=len(values), negative=np.sum(values < 0),
                                     q16=a, q50=b, q84=c, sd=np.std(values, ddof=1)))
    write(out/"mc.csv", rows)
    summaries = []
    for name, sign, key in dict.fromkeys((r["model"], r["orientation"], r["key"]) for r in rows):
        subset = [r for r in rows if (r["model"], r["orientation"], r["key"]) == (name, sign, key)]
        assert len(subset) == REPS
        vals = {k: np.array([a[k] for a in subset]) for k in ("q16", "q50", "q84", "sd")}
        rec = dict(model=name, orientation=sign, key=key, drawn=N*REPS,
                   used=sum(a["used"] for a in subset), negative=sum(a["negative"] for a in subset),
                   **{k: v.mean() for k, v in vals.items()},
                   **{"se_"+k: v.std(ddof=1)/np.sqrt(REPS) for k, v in vals.items()})
        lo, hi = targets.get(key, (None, None))
        rec.update(delta16=rec["q16"]-lo if lo is not None else "",
                   delta84=rec["q84"]-hi if hi is not None else "")
        summaries.append(rec)
    write(out/"uncertainty.csv", summaries)
    for r in summaries:
        if r["key"] in ("E_deg", "V_kms", "T_kyr", "nu_deg"):
            print(r["model"], r["orientation"], r["key"], r["used"],
                  "%.6f %.6f %.6f" % (r["q16"], r["q50"], r["q84"]))


if __name__ == "__main__":
    source, out = map(Path, sys.argv[1:])
    write(out/"Vbox.csv", vboxes())
    simulate(source, out)
