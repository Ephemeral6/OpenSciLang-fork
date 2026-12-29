#!/usr/bin/env python3
"""Independent verification script for OpenSciLang record legacy-1d31852d6324
(audit of Dierickx et al., 2025, Earth Syst. Sci. Data, 17, 6747-6762,
doi:10.5194/essd-17-6747-2025).

Uses Python standard library only. Never executes author R scripts.
Note: Raw .RData binaries inside the 52 MB Zenodo archive were not parsed;
the embedded historical/future numeric arrays are taken from the target
record for algebraic recomputation of Eqs. (B1)-(B7) vs Vautard.R vs exact LTV
and after_mean vs before_mean, while Fig. 4 UK 1h/24h cells were transcribed
and independently verified directly from published PDF p. 6754.
"""

import ast
import math
import sys


def compute_wgnv_wrnv(pairs, domain_values):
    domains = sorted(domain_values)
    gcms = sorted(set(g for g, _ in pairs))
    rcms = sorted(set(r for _, r in pairs))
    n_tot = len(pairs)
    n_dom = len(domains)
    n_gcm = len(gcms)
    n_rcm = len(rcms)

    v_tot = {}
    for k in domains:
        vals = domain_values[k]
        mu = sum(vals) / n_tot
        v_tot[k] = sum((v - mu) ** 2 for v in vals) / n_tot

    wgnv_pub = wgnv_code = wgnv_exact = bgnv_exact = 0.0
    max_wi = (0.0, "")
    cnrm_code_i = None
    for g in gcms:
        idxs = [i for i, (gg, _) in enumerate(pairs) if gg == g]
        ni = len(idxs)
        ss_norm = bn_norm = 0.0
        for k in domains:
            vals = domain_values[k]
            mu_k = sum(vals) / n_tot
            sub = [vals[i] for i in idxs]
            mu_ik = sum(sub) / ni
            ss_norm += sum((v - mu_ik) ** 2 for v in sub) / v_tot[k]
            bn_norm += ni * ((mu_ik - mu_k) ** 2) / v_tot[k]
        wi_pub = ss_norm / n_dom
        wi_code = ss_norm / (n_dom * n_rcm)
        wi_exact = ss_norm / (n_dom * ni)
        if wi_exact > max_wi[0]:
            max_wi = (wi_exact, g)
        if g == "CNRM":
            cnrm_code_i = wi_code
        wgnv_pub += (ni / n_tot) * wi_pub
        wgnv_code += (ni / n_tot) * wi_code
        wgnv_exact += (ni / n_tot) * wi_exact
        bgnv_exact += bn_norm / (n_dom * n_tot)

    wrnv_pub = wrnv_code = wrnv_exact = brnv_exact = 0.0
    for r in rcms:
        idxs = [i for i, (_, rr) in enumerate(pairs) if rr == r]
        nj = len(idxs)
        ss_norm = bn_norm = 0.0
        for k in domains:
            vals = domain_values[k]
            mu_k = sum(vals) / n_tot
            sub = [vals[i] for i in idxs]
            mu_jk = sum(sub) / nj
            ss_norm += sum((v - mu_jk) ** 2 for v in sub) / v_tot[k]
            bn_norm += nj * ((mu_jk - mu_k) ** 2) / v_tot[k]
        wrnv_pub += (nj / n_tot) * (ss_norm / n_dom)
        wrnv_code += (nj / n_tot) * (ss_norm / (n_dom * n_gcm))
        wrnv_exact += (nj / n_tot) * (ss_norm / (n_dom * nj))
        brnv_exact += bn_norm / (n_dom * n_tot)

    return {
        "pub": (wgnv_pub, wrnv_pub),
        "code": (wgnv_code, wrnv_code),
        "exact": (wgnv_exact, wrnv_exact),
        "ltv_sum": (wgnv_exact + bgnv_exact, wrnv_exact + brnv_exact),
        "max_wi": max_wi,
        "cnrm_code_i": cnrm_code_i,
    }


def gev_return_period(z, mu, sigma, xi):
    y = 1.0 + xi * (z - mu) / sigma
    g = math.exp(-(y ** (-1.0 / xi)))
    p = 1.0 - g
    return p, 1.0 / p


def main():
    print("== 1. Constructive Appendix B upper-bound counterexample ==")
    # N=4, 2 GCMs of size 2: GCM1 = [-1, +1], GCM2 = [0, 0]
    ce = compute_wgnv_wrnv([("G1", "R1"), ("G1", "R2"), ("G2", "R1"), ("G2", "R2")], {"d": [-1.0, 1.0, 0.0, 0.0]})
    print(f"Counterexample WGNV_1_exact={ce['max_wi'][0]:.4f} (>1, tight bound N/n1=2.0), weighted WGNV={ce['exact'][0]:.4f}, LTV sum={ce['ltv_sum'][0]:.12f}")

    print("\n== 2. Published Fig. 4 (PDF p. 6754) UK 1h & 24h counts and ARF rescaling ==")
    # Directly read from published essd-17-6747-2025.pdf p. 6754 (all 27 cells)
    fig4_uk_1h = [
        -39.2, -6.1, 24.2, 11.8, -14.6,
        -36.4, -0.9, 12.6, -0.7, -14.6, 20.1,
        -15.5, 17.7,
        -39.2, -5.2, 11.4, -11.6,
        -12.1, 3.1, -12.9, -23.6,
        -32.8, 4.7, 24.5, -3.6, -21.3, 42.7,
    ]
    fig4_uk_24h = [
        -0.2, 1.5, 16.5, 10.8, -18.0,
        -6.2, -5.0, 2.3, 2.4, -20.9, 1.1,
        -5.9, 2.3,
        -5.3, -9.8, 7.4, 1.9,
        -9.7, 3.2, -2.4, -27.0,
        -4.0, -4.1, 4.6, 3.5, -23.5, 7.7,
    ]
    n_neg_1h = sum(1 for v in fig4_uk_1h if v < 0)
    n_pos_1h = sum(1 for v in fig4_uk_1h if v > 0)
    n_neg_24h = sum(1 for v in fig4_uk_24h if v < 0)
    n_pos_24h = sum(1 for v in fig4_uk_24h if v > 0)
    print(f"Printed Fig. 4 UK 1h:  n={len(fig4_uk_1h)}, under(<0)={n_neg_1h}, over(>0)={n_pos_1h} (text p.6750 says 10 under -> INVERTED)")
    print(f"Printed Fig. 4 UK 24h: n={len(fig4_uk_24h)}, under(<0)={n_neg_24h}, over(>0)={n_pos_24h}")

    # Rescale by Berg et al. (2019) Table 2: spatial-only 1.03 vs combined 1.21
    scale = 1.03 / 1.21
    rescaled_1h = [((1.0 + v / 100.0) * scale - 1.0) * 100.0 for v in fig4_uk_1h]
    s_orig = sorted(fig4_uk_1h)
    s_resc = sorted(rescaled_1h)
    print(f"Berg 2019 double-count factor: 1.21/1.03={1.21/1.03:.4f} (1.04*1.16={1.04*1.16:.4f} ~ 1.21); obs depressed by {(scale-1)*100:.2f}%")
    print(f"UK 1h orig:     mean={sum(fig4_uk_1h)/27:+.2f}%, median={s_orig[13]:+.2f}%, under={n_neg_1h}/27")
    print(f"UK 1h rescaled: mean={sum(rescaled_1h)/27:+.2f}%, median={s_resc[13]:+.2f}%, under={sum(1 for v in rescaled_1h if v < 0)}/27")
    print(f"UK 1h rescaled positive (>0): {[round(v, 1) for v in sorted(v for v in rescaled_1h if v > 0)]}")

    print("\n== 3. Same-depth (D=50.0 mm) duration/RF probe & GEV return periods ==")
    d_mm = 50.0
    print(f"1h RF=1.21: I={d_mm/1.0/1.21:.3f} mm/h | 1h RF=1.03: I={d_mm/1.0/1.03:.3f} mm/h (+{(1.21/1.03-1)*100:.2f}%) | 24h RF=1.00: I={d_mm/24.0:.3f} mm/h")
    p1, t1 = gev_return_period(50.0, 15.0, 4.0, 0.10)
    p24, t24 = gev_return_period(50.0, 38.0, 9.0, 0.05)
    print(f"GEV probe D=50mm: 1h -> p={p1*100:.3f}%, T={t1:.1f} yr | 24h -> p={p24*100:.2f}%, T={t24:.2f} yr")
    print(f"Dataset file count control: (35*2 + 4)*2 = {(35*2 + 4)*2}")

    # Optional: load embedded arrays from target record's original.json if path provided
    if len(sys.argv) > 1:
        import json
        art = json.load(open(sys.argv[1], encoding="utf-8"))["draft"]["artifact"]
        src = art.split("```python\n", 1)[1].split("\n```", 1)[0]
        # Extract literal assignment blocks strictly via ast.literal_eval (never exec!)
        ns = {}
        tree = ast.parse(src)
        for node in tree.body:
            if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                name = node.targets[0].id
                if name in ("HIST_PAIRS", "HIST_RL", "FUT_RUNS", "FUT_AFTER_PCT", "FUT_BEFORE_PCT"):
                    ns[name] = ast.literal_eval(node.value)

        print("\n== 4. Historical WGNV/WRNV (embedded target-record arrays, ast.literal_eval) ==")
        for dur in ("1h", "6h", "12h", "24h", "48h", "72h"):
            dom = {c: ns["HIST_RL"][c][dur] for c in ns["HIST_RL"]}
            r = compute_wgnv_wrnv(ns["HIST_PAIRS"], dom)
            pg, pr = r["pub"]
            cg, cr = r["code"]
            eg, er = r["exact"]
            print(f"  {dur:>3}: Pub_B1-B7=({pg:.4f},{pr:.4f}) | Vautard.R=({cg:.4f},{cr:.4f}) | "
                  f"ExactLTV=({eg:.4f},{er:.4f}) | Err=({cg-eg:+.4f},{cr-er:+.4f}) | "
                  f"max_WGNV_i={r['max_wi'][0]:.4f} ({r['max_wi'][1]})")

        print("\n== 5. Future Sect. 4.2.1 after_mean (Eq. 1) vs before_mean (Fig. 7) ==")
        n_higher = n_total = 0
        min_diff, max_diff = 1e9, -1e9
        for reg in sorted(ns["FUT_AFTER_PCT"]):
            for dur in ("1h", "24h"):
                a = [v / 1.5 for v in ns["FUT_AFTER_PCT"][reg][dur]]
                b = [v / 1.5 for v in ns["FUT_BEFORE_PCT"][reg][dur]]
                ma, mb = sum(a) / len(a), sum(b) / len(b)
                mda, mdb = sorted(a)[len(a) // 2], sorted(b)[len(b) // 2]
                diff = mb - ma
                n_total += 1
                if diff > 0:
                    n_higher += 1
                min_diff = min(min_diff, diff)
                max_diff = max(max_diff, diff)
                print(f"  {reg} {dur:>3}: mean {ma:.3f}->{mb:.3f} (diff {diff:+.3f} %/C) | med {mda:.2f}->{mdb:.2f}")
        print(f"before_mean > after_mean in {n_higher}/{n_total} embedded pairs (diff range [{min_diff:+.3f}, {max_diff:+.3f}] %/C)")

        # Future Vautard.R bug sign flip (33 runs, 8 regions, using %/C values)
        print("\n== 6. Future Vautard.R sign flip (33 runs, 8 PRUDENCE regions) ==")
        for dur in ("1h", "24h"):
            dom_f = {reg: [v / 1.5 for v in ns["FUT_BEFORE_PCT"][reg][dur]] for reg in ns["FUT_BEFORE_PCT"]}
            rf = compute_wgnv_wrnv(ns["FUT_RUNS"], dom_f)
            print(f"  Fut {dur:>3} (before_mean): Vautard.R=({rf['code'][0]:.4f},{rf['code'][1]:.4f}) | "
                  f"ExactLTV=({rf['exact'][0]:.4f},{rf['exact'][1]:.4f}) | Err=({rf['code'][0]-rf['exact'][0]:+.4f},{rf['code'][1]-rf['exact'][1]:+.4f})")

    print("\nDONE")


if __name__ == "__main__":
    main()
