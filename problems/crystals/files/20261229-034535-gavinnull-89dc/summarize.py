"""Summaries of the branch-and-bound outputs.  Usage: python summarize.py run_AB.json [comp_AB.json ...]"""
import sys, json
import numpy as np

for fn in sys.argv[1:]:
    s = json.load(open(fn))
    if "regions" in s:          # comp_bb.py output
        print(fn, "complete" if s["complete"] else "INCOMPLETE", "seconds", s["seconds"])
        for K, r in s["regions"].items():
            print("   K = %-4s initial %6d evaluated %8d certified %8d FAIL %d min certified bound %s complete %s"
                  % (K, r["initial"], r["evaluated"], r["ok"], r["FAIL"], r["minlb"], r["complete"]))
        continue
    print(fn, "complete" if s["complete"] else "INCOMPLETE", "seconds", s["seconds"])
    print("   heights [%g, %g]^3, initial boxes %d, evaluated %d, certified > T2: %d, certified > T1 in residual: %d, FAIL %d, P=16 used %d"
          % (s["hlo"], s["hhi"], s["n_initial"], s["evaluated"], s["T2"], s["T1res"], s["FAIL"], s["P16"]))
    print("   smallest bound among T2 boxes %.10f (T2 = %.12f); among residual boxes %s (T1 = %.12f)"
          % (s["minlb_T2"], s["T2_target"], s["minlb_T1res"], s["T1_target"]))
    print("   optimal-scale range over certified T2 boxes", s["lam_range"], " levels", len(s["levels"]))
    print("   volume (u in oblique units): T2 %.6e, residual %.6e" % (s["vol_T2"], s["vol_T1res"]))
    r = s["residual"]
    if r:
        c = np.array([x[0] for x in r]); h = np.array([x[1] for x in r]); lb = np.array([x[2] for x in r])
        print("   residual boxes listed %d: u from %s to %s, h from %s to %s, half-widths %g..%g, smallest bound %.10f"
              % (len(r), np.round((c - h).min(0)[:2], 5), np.round((c + h).max(0)[:2], 5),
                 np.round((c - h).min(0)[2:], 5), np.round((c + h).max(0)[2:], 5), h.min(), h.max(), lb.min()))
