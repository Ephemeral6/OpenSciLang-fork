"""Floating-point control for smallgap.c (not part of the proof).

Samples 2-atom crystals Lambda u (Lambda + t) in plane coordinates (a,b,m,h,h')
of the small-gap region together with random shifts p and period step s,
keeps those that are reduced (u shortest, v shortest independent of u) and
admissible (all squared distances >= 0.72), computes -2E by a direct 3D sum,
and checks that `smallgap point` returns a larger value on a tiny box.
Biased towards the region found hardest in record 5429 (a=b~1.204, m~0, h~0.54).
Usage: python3 control.py NSAMPLES SEED
"""
import sys, subprocess
import numpy as np

def w(s):
    t = s ** -3
    return 2 * t - t * t

def crystal(a, b, m, h, hp, px, py, sx, sy):
    A = np.sqrt(a * b - m * m)
    u = np.array([np.sqrt(a), 0.0, 0.0])
    v = np.array([m / np.sqrt(a), A / np.sqrt(a), 0.0])
    H = h + hp
    g = sx * u + sy * v + np.array([0, 0, H])
    t = px * u + py * v + np.array([0, 0, h])
    return u, v, g, t

def score(u, v, g, t, R=9.0):
    """-2E = sum_{lam != 0} w(|lam|^2) + sum_lam w(|lam + t|^2) with r^-6 continuum tail."""
    M = np.array([u, v, g])
    vol = abs(np.linalg.det(M))
    Minv = np.linalg.inv(M)
    # index range large enough to contain the ball of radius R + |t|
    rng = [int(np.ceil((R + 2) * np.linalg.norm(Minv[:, k]))) + 1 for k in range(3)]
    I = np.arange(-rng[0], rng[0] + 1)
    J = np.arange(-rng[1], rng[1] + 1)
    K = np.arange(-rng[2], rng[2] + 1)
    ii, jj, kk = np.meshgrid(I, J, K, indexing="ij")
    P = ii[..., None] * u + jj[..., None] * v + kk[..., None] * g
    P = P.reshape(-1, 3)
    s0 = (P ** 2).sum(1)
    s1 = ((P + t) ** 2).sum(1)
    sel0 = (s0 > 1e-12) & (s0 < R * R)
    sel1 = s1 < R * R
    val = w(s0[sel0]).sum() + w(s1[sel1]).sum()
    tail = 2 * (2 * np.pi * 4 / (3 * vol * R ** 3))   # two sums of 2 r^-6 beyond R
    mind = min(s0[s0 > 1e-12].min(), s1.min())
    # reduction check: shortest vector a, shortest independent of u is b
    s0nz = s0[(s0 > 1e-12)]
    PP = P[(s0 > 1e-12)]
    cross = np.linalg.norm(np.cross(PP, u), axis=1)
    indep = cross > 1e-9 * np.sqrt(s0nz)
    red = (s0nz.min() >= np.dot(u, u) - 1e-9) and (s0nz[indep].min() >= np.dot(v, v) - 1e-9)
    return val + tail, mind, red

def main():
    n = int(sys.argv[1]); seed = int(sys.argv[2])
    rnd = np.random.default_rng(seed)
    done = 0; worst = np.inf; tries = 0
    while done < n and tries < 200 * n:
        tries += 1
        if rnd.random() < 0.5:   # near the hard region
            a = 1.204 + 0.03 * rnd.standard_normal(); b = a + abs(0.02 * rnd.standard_normal())
            m = abs(0.01 * rnd.standard_normal()); h = 0.54 - abs(0.03 * rnd.standard_normal())
            hp = 0.557 + 0.03 * rnd.standard_normal()
            px, py = 0.5 + 0.05 * rnd.standard_normal(2); sx, sy = 0.05 * rnd.standard_normal(2)
        else:
            a = rnd.uniform(0.72, 2); b = rnd.uniform(a, 2); m = rnd.uniform(0, a / 2)
            h = rnd.uniform(0, 0.54); hp = rnd.uniform(h, 1.3)
            px, py, sx, sy = rnd.random(4)
        if not (0.72 <= a <= b <= 2 and 0 <= m <= a / 2 and 0 <= h <= 0.54 and h <= hp <= 1.3):
            continue
        u, v, g, t = crystal(a, b, m, h, hp, px, py, sx, sy)
        val, mind, red = score(u, v, g, t)
        if mind < 0.72 or not red:
            continue
        out = subprocess.run(["./smallgap", "point", repr(a), repr(b), repr(m), repr(h), repr(hp), "1e-9", "9"],
                             capture_output=True, text=True).stdout
        tot = float(out.split("total")[1].split()[0])
        feas = int(out.split("feasible")[1].split()[0])
        gap = tot - val
        worst = min(worst, gap)
        done += 1
        print("%.6f %.6f %.6f %.6f %.6f p=(%.4f,%.4f) s=(%.4f,%.4f) direct %.6f bound %.6f feasible %d gap %.6f"
              % (a, b, m, h, hp, px, py, sx, sy, val, tot, feas, gap))
    print("samples %d tries %d min(bound - direct) %.6f" % (done, tries, worst))

if __name__ == "__main__":
    main()
