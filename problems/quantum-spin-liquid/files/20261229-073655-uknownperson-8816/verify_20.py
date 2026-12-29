"""Fast independent ED verification for N=20 torus + holdout extrapolation check."""
import math
import sys
import time
import numpy as np
from scipy import optimize
from scipy.sparse.linalg import eigsh

sys.path.insert(0, "problems/quantum-spin-liquid/files/20261229-073655-uknownperson-8816")
import verify_torus_ed as ed


def main():
    t0 = time.perf_counter()
    cl = ed.make_cluster((4, 2), (-2, 4))
    N = cl["N"]
    trans_luts = [ed.make_perm_lut(p, N) for p in cl["trans_perms"]]
    c4_lut = ed.make_perm_lut(cl["c4_perm"], N)
    print(f"Cluster N={N}, {len(cl['orbit_reps'])} k-orbits: {[(round(k[0]/math.pi,2), round(k[1]/math.pi,2)) for k in cl['orbit_reps']]}", flush=True)

    # Check Sz=0 dimension sum & neg control N2
    b0 = ed.generate_sz_basis(N, 10)
    reps0, rios0, bt0, sc0, sm0 = ed.build_trans_orbits(b0, trans_luts)
    tot_good = sum(
        int(np.sum(np.abs(np.array([np.exp(1j * (k[0]*r[0]+k[1]*r[1])) for r in cl["sites"]]) @ sm0.astype(np.complex128)) > 1e-6))
        for k in cl["ks"]
    )
    tot_bad = sum(
        int(np.sum(np.abs(np.array([np.exp(-2j * (k[0]*r[0]+k[1]*r[1])) for r in cl["sites"]]) @ sm0.astype(np.complex128)) > 1e-6))
        for k in cl["ks"]
    )
    assert tot_good == 184756
    print(f"Dim sum Sz=0: good={tot_good} (exact), neg N2 (-2ik.t)={tot_bad}  [{time.perf_counter()-t0:.2f}s]", flush=True)

    # Prepare Sz=1 and Sz=2 metadata (needed for S^2 and lowest triplet)
    b1 = ed.generate_sz_basis(N, 11)
    reps1, rios1, bt1, sc1, sm1 = ed.build_trans_orbits(b1, trans_luts)
    b2 = ed.generate_sz_basis(N, 12)
    reps2, rios2, bt2, sc2, sm2 = ed.build_trans_orbits(b2, trans_luts)

    # Build Gamma=(0,0) and M=(pi,pi) sectors first (they hold the GS, B singlet, and Neel triplet)
    def build_sec_pair(k, build_h12=True):
        sr0, n0, r2s0, ph0 = ed.build_sector_data(reps0, sc0, sm0, k, cl["sites"])
        sr1, n1, r2s1, ph1 = ed.build_sector_data(reps1, sc1, sm1, k, cl["sites"])
        sr2, n2, r2s2, ph2 = ed.build_sector_data(reps2, sc2, sm2, k, cl["sites"])
        out = {
            "k": k,
            "s0": {"sec_reps": sr0, "norms": n0, "phases": ph0},
            "s1": {"sec_reps": sr1, "norms": n1, "phases": ph1, "rep_to_sec": r2s1, "basis": b1, "rep_idx_of_state": rios1, "best_t": bt1},
            "s2": {"sec_reps": sr2, "norms": n2, "phases": ph2, "rep_to_sec": r2s2, "basis": b2, "rep_idx_of_state": rios2, "best_t": bt2},
        }
        if build_h12:
            out["s0"]["H1"] = ed.build_sector_bond_matrix(b0, sr0, n0, r2s0, rios0, bt0, ph0, cl["nn"])
            out["s0"]["H2"] = ed.build_sector_bond_matrix(b0, sr0, n0, r2s0, rios0, bt0, ph0, cl["nnn"])
            out["s1"]["H1"] = ed.build_sector_bond_matrix(b1, sr1, n1, r2s1, rios1, bt1, ph1, cl["nn"])
            out["s1"]["H2"] = ed.build_sector_bond_matrix(b1, sr1, n1, r2s1, rios1, bt1, ph1, cl["nnn"])
        return out

    k_gamma = (0.0, 0.0)
    k_m = (math.pi, math.pi)
    sec_g = build_sec_pair(k_gamma)
    sec_m = build_sec_pair(k_m)
    print(f"Gamma dim={len(sec_g['s0']['sec_reps'])}, M(Sz=1) dim={len(sec_m['s1']['sec_reps'])}  [{time.perf_counter()-t0:.2f}s]", flush=True)

    def gamma_singlets(g, k_eig=4, need_full=False):
        H = sec_g["s0"]["H1"] + g * sec_g["s0"]["H2"]
        evals, evecs = eigsh(H, k=k_eig, which="SA", tol=1e-12)
        idx = np.argsort(evals)
        evals, evecs = evals[idx], evecs[:, idx]
        res = []
        for m in range(k_eig):
            s2 = ed.s2_fast_sector_vec(evecs[:, m], sec_g["s0"]["sec_reps"], sec_g["s0"]["norms"], sec_g["s0"]["phases"], sec_g["s1"], 0, N)
            if abs(s2) < 0.05:
                full = ed.expand_to_full(evecs[:, m], sec_g["s0"]["sec_reps"], sec_g["s0"]["norms"], trans_luts, sec_g["s0"]["phases"], b0)
                c4 = ed.expectation_c4(full, b0, c4_lut)
                res.append((float(evals[m]), c4, full if need_full else None))
        return res

    def m_triplet(g):
        H = sec_m["s1"]["H1"] + g * sec_m["s1"]["H2"]
        evals, evecs = eigsh(H, k=2, which="SA", tol=1e-12)
        idx = np.argsort(evals)
        s2 = ed.s2_fast_sector_vec(evecs[:, idx[0]], sec_m["s1"]["sec_reps"], sec_m["s1"]["norms"], sec_m["s1"]["phases"], sec_m["s2"], 1, N)
        return float(evals[idx[0]]), s2

    print("\nTable (Gamma singlets, M triplet, SZP Table II/III check):", flush=True)
    for g in (0.0, 0.30, 0.40, 0.50, 0.55, 0.575, 0.59, 0.60, 0.70):
        sg = gamma_singlets(g, k_eig=4, need_full=True)
        et, s2t = m_triplet(g)
        e0, c4_0, f0 = sg[0]
        e1, c4_1, _ = sg[1]
        m2pp, m2p0 = ed.structure_factors(f0, b0, cl["sites"], N)
        print(
            f"  g={g:5.3f}  E0/N={e0/N:+.8f} (C4={c4_0:+.2f})  E1/N={e1/N:+.8f} (C4={c4_1:+.2f}, dS={e1-e0:.6f})  "
            f"dT={et-e0:.6f} (S2={s2t:.3f})  M2pp={m2pp:.7f}  M2p0={m2p0:.7f}",
            flush=True,
        )

    # Check ALL OTHER 4 momentum orbits at g=0.492 and g=0.584 to be sure no lower singlet/triplet hides there!
    print("\nAll-orbit check at g=0.49234 and g=0.58358:", flush=True)
    for k in cl["orbit_reps"]:
        if (abs(k[0]) < 1e-6 and abs(k[1]) < 1e-6) or (abs(abs(k[0])-math.pi) < 1e-6 and abs(abs(k[1])-math.pi) < 1e-6):
            continue
        sp = build_sec_pair(k)
        for gv in (0.49234, 0.58358):
            H0 = sp["s0"]["H1"] + gv * sp["s0"]["H2"]
            H1 = sp["s1"]["H1"] + gv * sp["s1"]["H2"]
            ev0, _ = eigsh(H0, k=2, which="SA", tol=1e-10)
            ev1, _ = eigsh(H1, k=1, which="SA", tol=1e-10)
            print(f"  k=({k[0]/math.pi:+.2f},{k[1]/math.pi:+.2f})pi g={gv:.5f}: min_Sz0={ev0.min():+.6f}  min_Sz1={ev1.min():+.6f}", flush=True)

    # Exact brentq roots
    gst = optimize.brentq(lambda g: gamma_singlets(g, k_eig=4)[1][0] - m_triplet(g)[0], 0.45, 0.52, xtol=1e-11)
    def f_ab(g):
        sg = gamma_singlets(g, k_eig=4)
        ea = [x[0] for x in sg if x[1] > 0][0]
        eb = [x[0] for x in sg if x[1] < 0][0]
        return ea - eb
    ggs = optimize.brentq(f_ab, 0.55, 0.60, xtol=1e-11)
    print(f"\nN=20 roots: g_st={gst:.10f}, g_gs(A->B)={ggs:.10f}", flush=True)

    # Holdout extrapolation check
    g16 = 0.4078012575
    g18 = 0.5007296873
    g20 = gst
    tot_ch = g20 - g16
    thresh = 0.5 * tot_ch
    print(f"\nHoldout check (g16={g16:.10f}, g18={g18:.10f}, g20={g20:.10f}, delta={tot_ch:.4f}, thresh={thresh:.4f}):")
    for name, p in (("A: 1/N", 1.0), ("B: 1/N^1.5", 1.5)):
        x16, x18, x20 = 16.0**(-p), 18.0**(-p), 20.0**(-p)
        a = (g16 - g18) / (x16 - x18)
        ginf = g16 - a * x16
        pred20 = ginf + a * x20
        err = pred20 - g20
        print(f"  {name:10s}: g_inf={ginf:.4f}  pred20={pred20:.4f}  err={err:+.4f}  (ratio |err|/thresh={abs(err)/thresh:.2f})")
    # Reference 16,20 line
    a_ref = (g16 - g20) / (1.0/16.0 - 1.0/20.0)
    print(f"  Ref 16,20 (1/N): g_inf={g16 - a_ref/16.0:.4f}")
    print(f"Elapsed: {time.perf_counter()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
