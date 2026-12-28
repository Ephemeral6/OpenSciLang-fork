#!/usr/bin/env python3
"""Group the minima into O skeletons and compare the vibrational part between hydrogen arrangements on one skeleton.

  families.py DIR FREQDIR        DIR: mb-pol-tight-*.xyz, FREQDIR: the matching .freq files (from vib.py)

Two minima share a skeleton when, with the same molecule numbering, the O atoms superpose to an RMSD below 0.3 A and the
set of hydrogen-bonded O-O pairs differs by at most 5 pairs. Hydrogen bonds as in water.bonds (O-O < 3.5 A, O-H...O > 150 deg).
Seconds of CPU; needs only numpy.
"""
import glob, os, sys
import numpy as np

R, CM = 0.00831446262, 0.01196265


def read(f):
    lines = open(f).read().split("\n")
    n = int(lines[0])
    return float([w for w in lines[1].split() if w.startswith("E=")][0][2:]), np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + n]])


def rmsd(a, b):
    a, b = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return float(np.sqrt(((a @ r - b) ** 2).sum(1).mean()))


def bonds(x):
    o, out = x[0::3], set()
    for i in range(len(o)):
        for h in (x[3 * i + 1], x[3 * i + 2]):
            for j in range(len(o)):
                if j != i and np.linalg.norm(o[j] - o[i]) < 3.5:
                    u, v = o[i] - h, o[j] - h
                    if u @ v / np.linalg.norm(u) / np.linalg.norm(v) < -np.cos(np.radians(30)):
                        out.add((i, j))
    return out


def fvib(w, t):
    e = CM * w[w > 0]
    return e.sum() / 2 + (R * t * np.log(-np.expm1(-e / (R * t))).sum() if t else 0.0)


def main():
    d, fd = sys.argv[1:3]
    s = {}
    for f in sorted(glob.glob(os.path.join(d, "mb-pol-tight-*.xyz"))):
        name = os.path.basename(f)[len("mb-pol-tight-"):-4]
        e, x = read(f)
        w = np.loadtxt(os.path.join(fd, f"mb-pol-tight-{name}.freq"))[:, 0]
        s[name] = {"E": e, "x": x, "hb": bonds(x), "zpe": fvib(w, 0), "f150": fvib(w, 150)}
    names = sorted(s, key=lambda k: s[k]["E"])
    fam, out = {}, []
    for k in names:
        for g in out:
            ref = g[0]
            pairs = lambda h: {tuple(sorted(p)) for p in h}
            if rmsd(s[k]["x"][0::3], s[ref]["x"][0::3]) < 0.3 and len(pairs(s[k]["hb"]) ^ pairs(s[ref]["hb"])) <= 5:
                g.append(k)
                break
        else:
            out.append([k])
    for i, g in enumerate(out):
        ref = g[0]
        print(f"skeleton {i + 1}: {len(g)} minima")
        for k in g:
            r = s[k]
            same = len(r["hb"] & s[ref]["hb"])
            print(f"  {k:42s} E {r['E']:11.4f}  HB {len(r['hb'])}  donor->acceptor shared with first {same:3d}  O rmsd {rmsd(r['x'][0::3], s[ref]['x'][0::3]):.3f}"
                  f"  ZPE {r['zpe']:9.2f}  F_vib(150 K) {r['f150']:8.2f}")
        if len(g) > 1:
            z, f = [s[k]["zpe"] for k in g], [s[k]["f150"] for k in g]
            print(f"  spread on this skeleton: ZPE {max(z) - min(z):.2f}, F_vib(150 K) {max(f) - min(f):.2f}, E {max(s[k]['E'] for k in g) - min(s[k]['E'] for k in g):.2f}")
    z, f = [s[k]["zpe"] for k in names], [s[k]["f150"] for k in names]
    print(f"\nall {len(names)} minima: ZPE spread {max(z) - min(z):.2f}, F_vib(150 K) spread {max(f) - min(f):.2f} kJ/mol")


if __name__ == "__main__":
    main()
