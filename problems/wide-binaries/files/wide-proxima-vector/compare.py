"""Inverse transformation and direct comparisons with the published numbers."""
import csv
from itertools import product, permutations
from pathlib import Path
import sys

import numpy as np

from camera import fit, project
from space import (AB, B1, GAL, GM, K, PC, PROX, T2, TAU, TIMES, arrow,
                   basis, observed, propagate, record, sky, star, write)


def rotation(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def inverse(source):
    with source.open() as f:
        p = {r["axis"]: float(r["solid"]) for r in csv.DictReader(f)}
    a, e, P = p["a_au"]/1000, p["e"], p["P_yr"]/1000
    i, l, w, E = np.deg2rad([p[k] for k in ("inc_deg", "node_deg", "arg_deg", "E_deg")])
    c, s = np.cos(i), np.sin(i)
    B = rotation(l) @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) @ rotation(w)
    assert np.max(abs(B.T @ B-np.eye(3))) < 1e-14
    b = np.sqrt(1-e*e)
    r = a*(B @ np.array([np.cos(E)-e, b*np.sin(E), 0.]))
    v = K*TAU*a/P/(1-e*np.cos(E))*(B @ np.array([-np.sin(E), b*np.cos(E), 0.]))
    m = TAU**2*a**3/P**2/GM
    check = dict(peri_diff_au=1000*a*(1-e)-p["peri_au"],
                 apo_diff_au=1000*a*(1+e)-p["apo_au"],
                 T_kyr=P*(1-(E-e*np.sin(E))/TAU), inferred_mass=m)
    return r, v, m, check


def signs(s):
    return "".join("+" if x == 1 else "-" for x in s)


def search(r, v):
    # Compare to rounded Galactic axes with all common axis orders and
    # independent signs. Half a printed unit corresponds to a score of .5.
    rows = []
    for order in permutations(range(3)):
        for a, b in product(product((1, -1), repeat=3), repeat=2):
            x = r[list(order)]*a
            u = v[list(order)]*b
            er = np.max(abs(x-B1[:3]))/(PC*1e-5)
            ev = np.max(abs(u-B1[3:6]))/.001
            rows.append(dict(indices="".join(str(k+1) for k in order),
                             r_sign=signs(a), v_sign=signs(b), common=int(a == b),
                             position_units=er, velocity_units=ev, worst=max(er, ev)))
    return sorted(rows, key=lambda x: x["worst"])


def flip(p):
    s = p.copy()
    s[4] *= -1
    return s


def models(source, scratch, out):
    r, v, mass, check = inverse(source)
    write(out/"apsides.csv", [check])
    options = search(r, v)
    write(out/"assignments.csv", options)
    ok = [item for item in options if item["worst"] <= .5]
    assert len(ok) == 1
    best = ok[0]
    assert (best["indices"], best["r_sign"], best["v_sign"]) == ("312", "+++", "+-+")
    # Assign the SAME 312 cyclic order to both vectors to predict what
    # the plotted orbit does in Galactic coordinates, without changing signs.
    c1 = np.r_[r[[2, 0, 1]], v[[2, 0, 1]], mass]
    recovered = np.load(scratch/"fit.npy")
    vc = flip(c1)
    nominal = vc.copy()
    nominal[6] = B1[6]
    base = {"C1": c1, "C1_V_reversed": vc, "C1_V_reversed_Mnom": nominal,
            "fit_from_sky": recovered, "B1": B1, "B1_V_reversed": flip(B1),
            "T2_raw": observed(offset=0.), "T2_pos": observed(change_v=False),
            "T2": observed(), "T2_V_reversed": flip(observed())}
    write(out/"states.csv", [record(k, s) for k, s in base.items()])
    stars = []
    for tag, table, shifted in [("AB", T2[:6], 0.), ("P_raw", T2[6:12], 0.),
                                ("P_shift", T2[6:12], 1.)]:
        pos, vel = star(table, shifted)
        stars.append(dict(star=tag, X=pos[0]/PC, Y=pos[1]/PC, Z=pos[2]/PC,
                          U=vel[0], V=vel[1], W=vel[2]))
    write(out/"stars.csv", stars)
    n, east, north = basis(*((AB+PROX)/2))
    m = np.array([-east, north, -n]) @ GAL.T
    local = []
    for key, state in base.items():
        z = m @ state[3:6]
        s = np.linalg.norm((m @ state[:3])[:2])
        vt = np.linalg.norm(z[:2])
        local.append(dict(model=key, west=z[0], north=z[1], toward=z[2],
                          speed=np.linalg.norm(z), s_kau=s, vsky_kms=vt,
                          u=vt/(K*np.sqrt(GM*state[6]/s))))
        assert abs((m @ state[:3]) @ z-state[:3] @ state[3:6]) < 1e-13
    write(out/"local.csv", local)
    return base


def compare(p, data, out):
    params, diff = fit(data["grid"])
    anchor = project(params, np.zeros(3))-data["anchor"]
    write(out/"camera.csv", [dict(grid_max=np.max(abs(diff)),
                                  grid_rms=np.sqrt(np.mean(diff**2)),
                                  center_max=np.max(abs(anchor)),
                                  **{f"p{i}": x for i, x in enumerate(params)})])
    alpha = np.rad2deg(np.arctan2(data["arrow"][1], -data["arrow"][0]))
    rows, stats = [], []
    for label, state in p.items():
        xyz, velocity = propagate(state)
        assert np.max(abs(xyz[0]-state[:3])) < 1e-11
        assert np.max(abs(velocity[0]-state[3:6])) < 1e-11
        curve, camera = sky(xyz), project(params, xyz)
        a, b = curve-data["sky"], camera-data["perspective"]
        for t, x, y, da, db in zip(TIMES, xyz, curve, a, b):
            rows.append(dict(model=label, t_kyr=t, X_kau=x[0], Y_kau=x[1], Z_kau=x[2],
                             dx_deg=y[0], dy_deg=y[1], sky_dx=da[0], sky_dy=da[1],
                             image_dx=db[0], image_dy=db[1]))
        stat = dict(model=label, sky_max_deg=np.max(abs(a)),
                    sky_rms_deg=np.sqrt(np.mean(a**2)), image_max=np.max(abs(b)),
                    image_rms=np.sqrt(np.mean(b**2)), arrow_deg=alpha,
                    arrow_error_deg=(arrow(state)-alpha+180) % 360-180)
        for key in ("speed", "dist"):
            t, obs = data[key].T
            r, v = propagate(state, t)
            prediction = np.linalg.norm(v if key == "speed" else r, axis=1)
            err = prediction-obs
            stat[key+"_n"] = len(t)
            stat[key+"_rms"] = np.sqrt(np.mean(err**2))
            stat[key+"_max"] = np.max(abs(err))
        stats.append(stat)
    write(out/"positions.csv", rows)
    write(out/"errors.csv", stats)
    print(*[v for v in stats if v["model"] in ("B1", "C1", "C1_V_reversed")], sep="\n")


if __name__ == "__main__":
    source, scratch, out = map(Path, sys.argv[1:])
    compare(models(source, scratch, out), np.load(scratch/"plots.npz"), out)
