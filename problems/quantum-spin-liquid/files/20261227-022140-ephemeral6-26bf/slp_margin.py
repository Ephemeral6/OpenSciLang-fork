"""Sensitivity of the extremal SLP results to a tightened tolerance: |C'-Chat| <= 1e-8*(1-m)."""
import sys, json
sys.argv = ["x", "../../dl", "none"]
src = open("sharp.py", encoding="utf-8").read().split('if __name__ == "__main__":')[0]
src = src.replace("b_ub = np.concatenate([1 - c0, 1 + c0])", "b_ub = np.concatenate([SHRINK - c0, SHRINK + c0])")
exec(src)
for SHRINK in (1.0, 1 - 1e-6, 1 - 1e-5):
    for g, t in ((0.0, (1, 2)), (0.5, (0, 1)), (0.55, (0, 1))):
        for s in (1, -1):
            r = slp(g, blist.index(t), s)
            print("shrink=1-%.0e g=%.2f %s sign=%+d dJ=%.15e viol=%+.1e last_step=%.1e" % (1 - SHRINK, g, t, s, r["dJ"], r["max_viol"], r["last_step"]), flush=True)
