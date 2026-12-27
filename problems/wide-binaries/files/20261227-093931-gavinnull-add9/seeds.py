"""Seed spread of the u-test excess reduction (record's orbit parameters: f(a) ~ a^-1.6 on [2,100] kau, thermal e,
select 18 < s_obs < 22 kau, normalise on vc(s_obs)), plus exceedance counts for the circular-orbit control.
Same computation as indep2.utest; needs indep.py in the same directory.
Usage: python seeds.py 50 g | python seeds.py 200 a | ...   (seeds 5001-5008)
       python seeds.py circ                                 (indep.py circular-orbit setting, seed 99: counts u>1)
"""
import sys
import numpy as np
from indep import PC, VC1, iso, perp_unit, sky, unit, fake, velocities, kepler, s_observed


def orbits(rng, n, adist, amin, amax, ecc):
    if adist == "opik":
        a = np.exp(rng.uniform(np.log(amin), np.log(amax), n))
    else:  # f(a) ~ a^-1.6
        p = -0.6
        a = (amin ** p + rng.random(n) * (amax ** p - amin ** p)) ** (1 / p)
    ee = np.zeros(n) if ecc == "circ" else np.sqrt(rng.random(n))
    M = rng.uniform(0, 2 * np.pi, n)
    Ecc = kepler(M, ee)
    xo = a * (np.cos(Ecc) - ee); yo = a * np.sqrt(1 - ee ** 2) * np.sin(Ecc)
    vfac = VC1 / np.sqrt(a) / (1 - ee * np.cos(Ecc))
    vxo = -vfac * np.sin(Ecc); vyo = vfac * np.sqrt(1 - ee ** 2) * np.cos(Ecc)
    u = iso(rng, n); w = perp_unit(rng, u)
    return xo[:, None] * u + yo[:, None] * w, vxo[:, None] * u + vyo[:, None] * w


def run(rng, rel, vrel, d_pc, model):
    n = len(rel)
    n1 = iso(rng, n)
    z = (rel * n1).sum(-1)
    sv = rel - z[:, None] * n1
    s = np.linalg.norm(sv, axis=-1)
    d = d_pc * PC
    so = s_observed(n1, z, s, d)
    k = (so > 1.8e4) & (so < 2.2e4)
    n1, z, s, so, vrel, e = n1[k], z[k], s[k], so[k], vrel[k], unit(sv[k])
    V = velocities(rng, k.sum(), model)
    obs, nm = fake(n1, e, s, z, d, V, V + vrel)
    truev = sky(vrel, nm)
    E, _ = fake(n1, e, s, np.zeros(len(s)), d, V, V)
    vcs = VC1 / np.sqrt(so)
    u0, uT, uR = [np.linalg.norm(v, axis=-1) / vcs for v in (truev, obs, obs - E)]
    return u0, uT, uR


def seeds(d_pc, model):
    reds = []
    for seed in range(5001, 5009):
        rng = np.random.default_rng(seed)
        rel, vrel = orbits(rng, 8000000, "pow1.6", 2e3, 1e5, "thermal")
        u0, uT, uR = run(rng, rel, vrel, d_pc, model)
        f0, fT, fR = [np.mean(x > 1) for x in (u0, uT, uR)]
        red = 100 * (1 - (fR - f0) / (fT - f0))
        reds.append(red)
        print("  seed=%d d=%3d model=%s N=%d: P(u>1) %.4f/%.4f/%.4f  excess %.5f -> %.5f  reduction %.1f%%"
              % (seed, d_pc, model, len(u0), f0, fT, fR, fT - f0, fR - f0, red), flush=True)
    r = np.array(reds)
    print("d=%d model=%s: reduction mean %.1f%%  sd %.1f%% (ddof=1)  range %.1f-%.1f%%"
          % (d_pc, model, r.mean(), r.std(ddof=1), r.min(), r.max()))


def circ():
    """indep.py circular-orbit setting (Opik a in [1,100] kau, d=50 pc, seed 99): count u>1 in the 'none' column."""
    for model in ["a", "g"]:
        rng = np.random.default_rng(99)
        rel, vrel = orbits(rng, 6000000, "opik", 1e3, 1e5, "circ")
        u0, uT, uR = run(rng, rel, vrel, 50, model)
        print("  circ model=%s N=%d: count(u0>1)=%d  max u0=%.10f  P(u>1) none %.6f"
              % (model, len(u0), np.sum(u0 > 1), u0.max(), np.mean(u0 > 1)))


if __name__ == "__main__":
    if sys.argv[1] == "circ":
        circ()
    else:
        seeds(int(sys.argv[1]), sys.argv[2])
