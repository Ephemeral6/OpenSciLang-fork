import csv
import math
import os
import pathlib
import numpy as np
from scipy.special import erf

REPO = pathlib.Path(os.environ.get("OPENSCI_REPO") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..")))
A3A9_DIR = REPO / "problems" / "wide-binaries" / "files" / "20261227-015556-ephemeral6-a3a9"

AU_M = 1.495978707e11
PC_AU = 206264.806247
GM_SUN = 1.32712440018e20  # m^3/s^2
# Conversion: 1 au / yr? We use SI or (au, km/s) directly:
V_UNIT_KMS = math.sqrt(GM_SUN / AU_M) / 1000.0  # circular speed at 1 au in km/s (~29.78469 km/s)


def solve_kepler(M, e, iters=10):
    E = M.copy()
    hi = e > 0.8
    E[hi] = np.pi
    for _ in range(iters):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E -= dE
    res = float(np.max(np.abs(E - e * np.sin(E) - M)))
    return E, res


def rand_quat_rotate(rng, v):
    # v: (N, 3) -> rotated isotropic (N, 3)
    N = v.shape[0]
    u1 = rng.random(N)
    u2 = rng.random(N) * (2.0 * np.pi)
    u3 = rng.random(N) * (2.0 * np.pi)
    s1 = np.sqrt(1.0 - u1)
    s2 = np.sqrt(u1)
    q0 = s1 * np.sin(u2)
    q1 = s1 * np.cos(u2)
    q2 = s2 * np.sin(u3)
    q3 = s2 * np.cos(u3)
    qv = np.stack([q1, q2, q3], axis=1)
    t = 2.0 * np.cross(qv, v)
    return v + q0[:, None] * t + np.cross(qv, t)


def sample_pairs(d_pc, n_keep_target, seed, flat_z=False):
    rng = np.random.default_rng(seed)
    d_au = d_pc * PC_AU
    a_min, a_max = 2e3, 1e5
    beta = 1.6
    # CDF inverse for p(a) ~ a^-beta => a^(1-beta) uniform
    p_exp = 1.0 - beta  # -0.6
    lo_p, hi_p = a_min ** p_exp, a_max ** p_exp
    batch = 250000
    parts = {k: [] for k in ("u_none", "u_cd", "u_vr", "kZ", "z_over_s", "dplx_true", "d1_pc", "d2_pc", "s_obs", "vc", "n1", "n2", "nm", "mu1", "mu2", "V", "z_pc")}
    max_res = 0.0
    got = 0
    while got < n_keep_target:
        a = (lo_p + (hi_p - lo_p) * rng.random(batch)) ** (1.0 / p_exp)
        e = np.sqrt(rng.random(batch))
        e = np.minimum(e, 0.999)
        M = rng.random(batch) * (2.0 * np.pi)
        E, res = solve_kepler(M, e, iters=12)
        max_res = max(max_res, res)
        cosE = np.cos(E)
        sinE = np.sin(E)
        sq = np.sqrt(1.0 - e * e)
        r_orb = np.stack([a * (cosE - e), a * sq * sinE, np.zeros(batch)], axis=1)
        r_mag = a * (1.0 - e * cosE)
        # velocity in km/s
        v_fac = V_UNIT_KMS * np.sqrt(a) / r_mag
        v_orb = np.stack([-v_fac * sinE, v_fac * sq * cosE, np.zeros(batch)], axis=1)
        # isotropic orientation
        r = rand_quat_rotate(rng, r_orb)
        dv = rand_quat_rotate(rng, v_orb)
        # star 1 direction n1 on S^2
        # By isotropy we can put n1 = (0,0,1) without loss of generality if V is isotropic Gaussian
        # (Use full random n1 only for exact parity — actually n1=(0,0,1) is mathematically identical!)
        if flat_z:
            # Force star 2 at same distance d_au along n1
            r[:, 2] = 0.0
            # Keep perpendicular separation
        p1 = np.zeros((batch, 3))
        p1[:, 2] = d_au
        p2 = p1 + r
        if flat_z:
            d2 = d_au
            p2 = p2 * (d_au / np.linalg.norm(p2, axis=1, keepdims=True))
        d1 = np.full(batch, d_au)
        d2 = np.linalg.norm(p2, axis=1)
        n2 = p2 / d2[:, None]
        # angular separation angle(n1, n2) = acos(n2_z) -> use atan2(hypot(x,y), z) for precision
        ang = np.arctan2(np.hypot(n2[:, 0], n2[:, 1]), n2[:, 2])
        s_obs = d_au * ang
        mask = (s_obs >= 18000.0) & (s_obs <= 22000.0)
        if not np.any(mask):
            continue
        idx = np.where(mask)[0][:max(1, n_keep_target - got)]
        r_k = r[idx]
        dv_k = dv[idx]
        d1_k = d1[idx]
        d2_k = d2[idx]
        n2_k = n2[idx]
        n1_k = np.zeros_like(n2_k)
        n1_k[:, 2] = 1.0
        nm_k = n1_k + n2_k
        nm_k /= np.linalg.norm(nm_k, axis=1, keepdims=True)
        s_k = s_obs[idx]
        nk = len(idx)
        V_k = rng.normal(0.0, 25.0, size=(nk, 3))
        v1 = V_k
        v2 = V_k + dv_k
        # proper motions in km/s per au
        mu1 = (v1 - (np.sum(v1 * n1_k, axis=1, keepdims=True) * n1_k)) / d1_k[:, None]
        mu2 = (v2 - (np.sum(v2 * n2_k, axis=1, keepdims=True) * n2_k)) / d2_k[:, None]

        def proj_nm(vec):
            return vec - np.sum(vec * nm_k, axis=1, keepdims=True) * nm_k

        vc = V_UNIT_KMS / np.sqrt(s_k)
        dv_none = proj_nm(dv_k)
        dv_cd = proj_nm(d1_k[:, None] * (mu2 - mu1))
        # Exact equal-distance perspective term for V_r along n_m
        # Using star 1 true velocity radial component on n2-n1:
        # Equal-distance perspective term: -(V . nm) * (n2 - n1)
        Vr1 = np.sum(v1 * n1_k, axis=1, keepdims=True)
        Vr2 = np.sum(v2 * n2_k, axis=1, keepdims=True)
        # In exact equal-distance formula (d1=d2=d): d*(mu2 - mu1) = dv_perp - V_r*(n2 - n1) + O(ang^2)
        # Exact: subtract d1 * [ -(v1.n2)n2/d1 + (v1.n1)n1/d1 ]? Wait: exact perspective term is
        # V_proj(d1=d2) = (v1 - (v1.n2)n2) - (v1 - (v1.n1)n1) = (v1.n1)n1 - (v1.n2)n2
        # Let's compute pure V contribution:
        mu1_V = (V_k - np.sum(V_k * n1_k, axis=1, keepdims=True) * n1_k) / d1_k[:, None]
        mu2_V = (V_k - np.sum(V_k * n2_k, axis=1, keepdims=True) * n2_k) / d2_k[:, None]
        # Perspective term (same distance d1): V_k . nm * (n1 - n2)
        persp = np.sum(V_k * nm_k, axis=1, keepdims=True) * (n1_k - n2_k)
        # Check Z = proj_nm(d1*(mu2_V - mu1_V) - persp)
        Z_vec = proj_nm(d1_k[:, None] * (mu2_V - mu1_V) - persp)
        Z_mag = np.linalg.norm(Z_vec, axis=1)
        # For dv_vr: subtract exact equal-distance perspective term from dv_cd
        dv_vr = dv_cd - proj_nm(persp)

        d1_pc = d1_k / PC_AU
        d2_pc = d2_k / PC_AU
        z_pc = r_k[:, 2] / PC_AU
        dplx_true = (1000.0 / d1_pc) - (1000.0 / d2_pc)
        kZ = (Z_mag / vc) * d_pc / ((s_k / 1e4) ** 1.5)

        parts["u_none"].append(np.linalg.norm(dv_none, axis=1) / vc)
        parts["u_cd"].append(np.linalg.norm(dv_cd, axis=1) / vc)
        parts["u_vr"].append(np.linalg.norm(dv_vr, axis=1) / vc)
        parts["kZ"].append(kZ)
        parts["z_over_s"].append(np.abs(r_k[:, 2]) / s_k)
        parts["dplx_true"].append(dplx_true)
        parts["d1_pc"].append(d1_pc)
        parts["d2_pc"].append(d2_pc)
        parts["s_obs"].append(s_k)
        parts["vc"].append(vc)
        parts["n1"].append(n1_k)
        parts["n2"].append(n2_k)
        parts["nm"].append(nm_k)
        parts["mu1"].append(mu1)
        parts["mu2"].append(mu2)
        parts["V"].append(V_k)
        parts["z_pc"].append(z_pc)
        got += nk
    out = {k: np.concatenate(v, axis=0) for k, v in parts.items()}
    return out, max_res


def audit_sweep_csv():
    print("=== 1. AUDIT sweep.csv & output.txt ===")
    with open(A3A9_DIR / "sweep.csv", "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    print(f"  sweep.csv rows = {len(rows)} (4 distances x (1 uncut + 12 cuts + 4 own-dist) = 68)")
    assert len(rows) == 68
    uncut = {int(r["d"]): r for r in rows if r["n"] == "none"}
    by_key = {(int(r["d"]), float(r["sig"]), int(r["n"])): r for r in rows if r["n"] in ("2", "3", "6")}
    r25 = by_key[(25, 0.02, 3)]
    u25 = uncut[25]
    kz_chg = 100.0 * (float(r25["kZ_med"]) / float(u25["kZ_med"]) - 1.0)
    u1_chg = 100.0 * (float(r25["P1_none"]) / float(u25["P1_none"]) - 1.0)
    exc_chg = 100.0 * (float(r25["exc_cd"]) / float(u25["exc_cd"]) - 1.0)
    print(f"  csv (25, 0.02, 3): eta={float(r25['eta']):.2f}, keep={float(r25['keep']):.4f}, kZ_chg={kz_chg:+.1f}%, u1_none_chg={u1_chg:+.1f}%, exc_cd_chg={exc_chg:+.1f}%")
    for d in (100, 200):
        for s in (0.02, 0.05, 0.1):
            r = by_key[(d, s, 3)]
            u = uncut[d]
            chg = 100.0 * (float(r["kZ_med"]) / float(u["kZ_med"]) - 1.0)
            assert abs(chg) < 1.0, f"unexpected change at {(d,s,3)}: {chg}"
    print("  all d>=100, sig>=0.02, n=3 rows have |kZ_med_chg| < 1.0%: True")


def main():
    audit_sweep_csv()

    # 2. Controls at d=50 pc (60k kept systems each)
    print("\n=== 2. INDEPENDENT CONTROLS (d=50 pc, N_keep=60000) ===")
    data50, res50 = sample_pairs(50.0, 60000, seed=101)
    rng_n = np.random.default_rng(701)
    e1 = rng_n.normal(0.0, 1.0, size=len(data50["dplx_true"]))
    e2 = rng_n.normal(0.0, 1.0, size=len(data50["dplx_true"]))
    dplx = data50["dplx_true"]
    kz0 = float(np.median(data50["kZ"]))
    print(f"  Kepler max res={res50:.2e}, N={len(dplx)}, kZ_med={kz0:.4f}, P(u_none>sqrt2)={np.mean(data50['u_none']>math.sqrt(2)):.6f}, max_u_none={np.max(data50['u_none']):.5f}")
    # C1 huge sigma
    m_c1 = np.abs(dplx + 1e3 * (e1 - e2)) < 3 * math.sqrt(2) * 1e3
    print(f"  C1 (sig=1e3, n=3): keep={np.mean(m_c1):.5f} (erf={erf(3/math.sqrt(2)):.5f}), kZ_med={np.median(data50['kZ'][m_c1]):.4f} vs {kz0:.4f}")
    # C2 flat z
    flat50, _ = sample_pairs(50.0, 30000, seed=102, flat_z=True)
    ef1 = rng_n.normal(0.0, 1.0, size=len(flat50["dplx_true"]))
    ef2 = rng_n.normal(0.0, 1.0, size=len(flat50["dplx_true"]))
    for nsig in (2, 3, 6):
        mk = np.abs(flat50["dplx_true"] + 0.02 * (ef1 - ef2)) < nsig * math.sqrt(2) * 0.02
        print(f"  C2 flat z (n={nsig}): keep={np.mean(mk):.5f} (erf={erf(nsig/math.sqrt(2)):.5f}), kZ_med={np.median(flat50['kZ']):.2e}")
    # C4 first-order analytic vs actual
    dplx_fo = 1000.0 * data50["z_pc"] / (50.0 ** 2)
    for sig, nsig in [(0.02, 2), (0.02, 3), (0.05, 2), (0.05, 3)]:
        mk = np.abs(dplx + sig * (e1 - e2)) < nsig * math.sqrt(2) * sig
        # expected keep under first-order normal
        th = nsig * math.sqrt(2) * sig
        sd = math.sqrt(2) * sig
        p_exp = 0.5 * (erf((th - dplx_fo) / (math.sqrt(2) * sd)) + erf((th + dplx_fo) / (math.sqrt(2) * sd)))
        exp_n = float(np.sum(p_exp))
        var_n = float(np.sum(p_exp * (1 - p_exp)))
        zval = (np.sum(mk) - exp_n) / math.sqrt(var_n)
        print(f"  C4 (sig={sig}, n={nsig}): kept={int(np.sum(mk))} exp={exp_n:.1f}+-{math.sqrt(var_n):.1f} z={zval:+.2f}")
    # C5 arcsec bug (forgot x1000)
    mk_bug = np.abs(dplx / 1000.0 + 0.02 * (e1 - e2)) < 3 * math.sqrt(2) * 0.02
    th = 3 * math.sqrt(2) * 0.02
    sd = math.sqrt(2) * 0.02
    p_exp = 0.5 * (erf((th - dplx_fo) / (math.sqrt(2) * sd)) + erf((th + dplx_fo) / (math.sqrt(2) * sd)))
    exp_n, var_n = float(np.sum(p_exp)), float(np.sum(p_exp * (1 - p_exp)))
    print(f"  C5 arcsec bug (sig=0.02, n=3): kept={int(np.sum(mk_bug))} exp={exp_n:.1f} z={(np.sum(mk_bug)-exp_n)/math.sqrt(var_n):+.1f}")
    # C6 shuffled dplx
    dplx_sh = dplx.copy()
    rng_n.shuffle(dplx_sh)
    for sig in (0.01, 0.02):
        mk_r = np.abs(dplx + sig * (e1 - e2)) < 3 * math.sqrt(2) * sig
        mk_s = np.abs(dplx_sh + sig * (e1 - e2)) < 3 * math.sqrt(2) * sig
        print(f"  C6 (sig={sig}, n=3): real kZ_med={np.median(data50['kZ'][mk_r]):.4f}, shuffled={np.median(data50['kZ'][mk_s]):.4f}, uncut={kz0:.4f}")

    # 3. Sweep across d in {25, 50, 100, 200} pc (n=3 + own-distance+Vr)
    print("\n=== 3. INDEPENDENT SWEEP (n=3, N_keep=60000 per d) ===")
    for d_pc in (25, 50, 100, 200):
        dat = data50 if d_pc == 50 else sample_pairs(float(d_pc), 60000, seed=200 + d_pc)[0]
        N = len(dat["dplx_true"])
        rng_d = np.random.default_rng(7000 + d_pc)
        en1 = rng_d.normal(0.0, 1.0, size=N)
        en2 = rng_d.normal(0.0, 1.0, size=N)
        kz_unc = float(np.median(dat["kZ"]))
        p1_n0 = float(np.mean(dat["u_none"] > 1.0))
        p1_c0 = float(np.mean(dat["u_cd"] > 1.0))
        p1_v0 = float(np.mean(dat["u_vr"] > 1.0))
        exc_c0 = p1_c0 - p1_n0
        exc_v0 = p1_v0 - p1_n0
        print(f"\n  [d={d_pc} pc, N={N}] uncut: kZ_med={kz_unc:.3f}, |z|/s_med={np.median(dat['z_over_s']):.3f}, "
              f"P(u>1) none/cd/vr={p1_n0:.4f}/{p1_c0:.4f}/{p1_v0:.4f}, exc_cd={exc_c0:.4f}, exc_vr={exc_v0:.4f}")
        for sig in (0.01, 0.02, 0.05, 0.1):
            eta = 1000.0 * (20000.0 / PC_AU) / (d_pc * d_pc * math.sqrt(2.0) * sig)
            mk = np.abs(dat["dplx_true"] + sig * (en1 - en2)) < 3.0 * math.sqrt(2.0) * sig
            kz_c = float(np.median(dat["kZ"][mk]))
            p1_nc = float(np.mean(dat["u_none"][mk] > 1.0))
            exc_cc = float(np.mean(dat["u_cd"][mk] > 1.0)) - p1_nc
            exc_vc = float(np.mean(dat["u_vr"][mk] > 1.0)) - p1_nc
            print(f"    sig={sig:<4g} eta={eta:5.2f}: keep={np.mean(mk):.3f} kZ={100*(kz_c/kz_unc-1):+6.1f}% "
                  f"|z|/s={np.median(dat['z_over_s'][mk]):.3f} P1_none={100*(p1_nc/p1_n0-1):+6.1f}% "
                  f"exc_cd={100*(exc_cc/exc_c0-1):+6.1f}% exc_vr={100*(exc_vc/exc_v0-1):+6.1f}%")
        # Own-distance + exact Vr
        own_strs = []
        for sig in (0.01, 0.02, 0.05, 0.1):
            plx1 = 1000.0 / dat["d1_pc"] + sig * en1
            plx2 = 1000.0 / dat["d2_pc"] + sig * en2
            d1m = (1000.0 / plx1) * PC_AU
            d2m = (1000.0 / plx2) * PC_AU
            # Exact perspective term using true V.nm
            persp = np.sum(dat["V"] * dat["nm"], axis=1, keepdims=True) * (dat["n1"] - dat["n2"])
            dv_own = d2m[:, None] * dat["mu2"] - d1m[:, None] * dat["mu1"] - persp
            dv_own_p = dv_own - np.sum(dv_own * dat["nm"], axis=1, keepdims=True) * dat["nm"]
            u_own = np.linalg.norm(dv_own_p, axis=1) / dat["vc"]
            own_strs.append(f"{float(np.mean(u_own > 1.0)) - p1_n0:.4f}")
        print(f"    own-dist+Vr excess (0.01/0.02/0.05/0.1): {' / '.join(own_strs)}")

    print("\nALL INDEPENDENT CHECKS DONE.")


if __name__ == "__main__":
    main()
