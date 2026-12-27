"""Sensitivity of the panel-d ERA5 slope to RANSAC seed and inlier tolerance.
Run: python -I sensitivity.py FIG7.png   (imports fig7_trend.py from the same folder)"""
import sys, os, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig7_trend as F
orig = F.ransac
res = []
for tol in (1.5, 2.0, 3.0):
    for seed in (1, 2, 3):
        F.ransac = lambda xs, ys, tol=tol, seed=seed, **k: orig(xs, ys, tol=tol, seed=seed)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            out = F.run_figure(sys.argv[1])
        print(f"tol={tol} seed={seed}: " + "  ".join(f"{k}: ERA5 {v[0]:+.3f} NCEP {v[1]:+.3f}" for k, v in out.items()))
