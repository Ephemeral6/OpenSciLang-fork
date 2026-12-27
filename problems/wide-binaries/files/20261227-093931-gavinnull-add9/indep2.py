"""Follow-up with my own code (indep.py): u test with the record's orbit parameters, k values, tight r cap.
Usage: python indep2.py   (seed 4243)
"""
import numpy as np
from indep import PC, VC1, iso, perp_unit, sky, unit, fake, velocities, terms, kepler, s_observed


def utest(adist, amin, amax, d_pc, model, seed, n=8000000, sep="obs"):
    """sep='obs': select 18<s_obs<22 kau and use vc(s_obs), s_obs = d*atan(s/(d+z)) (as the record); 'true': true s."""
    rng = np.random.default_rng(seed)
    if adist == "opik":
        a = np.exp(rng.uniform(np.log(amin), np.log(amax), n))
    else:  # f(a) ~ a^-1.6
        p = -0.6
        a = (amin ** p + rng.random(n) * (amax ** p - amin ** p)) ** (1 / p)
    ee = np.sqrt(rng.random(n))
    M = rng.uniform(0, 2 * np.pi, n)
    Ecc = kepler(M, ee)
    xo = a * (np.cos(Ecc) - ee); yo = a * np.sqrt(1 - ee ** 2) * np.sin(Ecc)
    vfac = VC1 / np.sqrt(a) / (1 - ee * np.cos(Ecc))
    vxo = -vfac * np.sin(Ecc); vyo = vfac * np.sqrt(1 - ee ** 2) * np.cos(Ecc)
    u = iso(rng, n); w = perp_unit(rng, u)
    rel = xo[:, None] * u + yo[:, None] * w
    vrel = vxo[:, None] * u + vyo[:, None] * w
    n1 = iso(rng, n)
    z = (rel * n1).sum(-1)
    sv = rel - z[:, None] * n1
    s = np.linalg.norm(sv, axis=-1)
    d = d_pc * PC
    so = s_observed(n1, z, s, d) if sep == "obs" else s
    k = (so > 1.8e4) & (so < 2.2e4)
    n1, z, s, so, vrel, e = n1[k], z[k], s[k], so[k], vrel[k], unit(sv[k])
    V = velocities(rng, k.sum(), model)
    obs, nm = fake(n1, e, s, z, d, V, V + vrel)
    truev = sky(vrel, nm)
    E, _ = fake(n1, e, s, np.zeros(len(s)), d, V, V)
    vcs = VC1 / np.sqrt(so)
    uu = lambda vv: np.linalg.norm(vv, axis=-1) / vcs
    u0, uT, uR = uu(truev), uu(obs), uu(obs - E)
    f0, fT, fR = [np.mean(x > 1) for x in (u0, uT, uR)]
    g0, gT, gR = [np.mean(x > np.sqrt(2)) for x in (u0, uT, uR)]
    print("  sep=%s %s a[%g,%g] d=%3d model=%s N=%d: med u %.3f/%.3f/%.3f  P(u>1) %.4f/%.4f/%.4f  P(u>sqrt2) %.5f/%.5f/%.5f  excess-reduction %.1f%%"
          % (sep, adist, amin, amax, d_pc, model, k.sum(), np.median(u0), np.median(uT), np.median(uR),
             f0, fT, fR, g0, gT, gR, 100 * (1 - (fR - f0) / (fT - f0))))


def main():
    print("== k values (k = ratio*d*sqrt(M)/(s/10kau)^1.5), s=20 kau, d=100 pc, cap 1 pc")
    s_au = 2e4; vc = VC1 / np.sqrt(s_au)
    for model in ["a", "g"]:
        for beta in [1.0, 1.6]:
            r = terms(np.random.default_rng(21), 400000, s_au, 100, beta, model)
            kf = 100 / 2 ** 1.5 / vc
            print("  model=%s beta=%.1f: kE med %.3f q90 %.3f | kZ med %.3f q90 %.3f | kT med %.3f q90 %.3f | P(Z>E)=%.3f"
                  % (model, beta, kf * np.median(r["E"]), kf * np.quantile(r["E"], .9), kf * np.median(r["Z"]),
                     kf * np.quantile(r["Z"], .9), kf * np.median(r["T"]), kf * np.quantile(r["T"], .9),
                     np.mean(r["Z"] > r["E"])))
    print("== tight cap 0.15 pc, gauss 25, s=20 kau, d=100 pc")
    for beta in [1.0, 1.6]:
        r = terms(np.random.default_rng(23), 400000, s_au, 100, beta, "g", cap_pc=0.15)
        kf = 100 / 2 ** 1.5 / vc
        print("  beta=%.1f: kZ med %.3f  medZ/medE %.3f" % (beta, kf * np.median(r["Z"]), np.median(r["Z"]) / np.median(r["E"])))
    print("== u test, columns: none / common distance / minus exact E")
    for d_pc in [50, 100, 200]:
        for model in ["g", "a"]:
            utest("pow1.6", 2e3, 1e5, d_pc, model, 4243)
    for model in ["g", "a"]:
        utest("opik", 2e3, 1e5, 50, model, 4243)
    print("== same, but selecting and normalising on true projected separation s (first-round convention)")
    for model in ["g", "a"]:
        utest("pow1.6", 2e3, 1e5, 50, model, 4243, sep="true")


if __name__ == "__main__":
    main()
