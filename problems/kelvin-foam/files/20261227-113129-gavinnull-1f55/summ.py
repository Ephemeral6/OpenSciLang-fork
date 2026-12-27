import json, sys
rows = [json.loads(l) for l in open(sys.argv[1])]
print(f"{'name':12s} {'n':>3s} {'nv':>4s} {'S_rebuilt':>18s} {'|dS_json|':>9s} {'kkt0':>8s} {'kktP':>8s} {'dSpol':>9s} {'ntan':>4s} {'nred':>4s} {'ev_min':>9s} {'ev_max':>7s} neg {'dlam':>7s} {'nocurv':>8s} {'soft t=1e-2,3e-3':>17s} {'S_repol-S':>9s}")
for r in rows:
    if "error" in r:
        print(r); continue
    sr = r["curve_soft_ratio"]
    print(f"{r['name'][-6:]:12s} {r['n']:3d} {r['nv']:4d} {r['S_rebuilt']:.15f} {abs(r['S_rebuilt']-r['S_json']):9.1e} {r['kkt_rebuilt']:8.1e} {r['kkt_polished']:8.1e} {r['dS_polish']:9.1e} "
          f"{r['ntangent']:4d} {r['nreduced']:4d} {r['ev_min']:9.5f} {r['ev_max']:7.3f} {r['n_neg']:3d} {r['lambda_alt_ev_min_change']:7.1e} {r['nocurv_ev_min']:8.4f} "
          f"{sr[0][1]:8.5f} {sr[1][1]:8.5f} {r['S_repolished']-r['S_polished']:9.1e}")
