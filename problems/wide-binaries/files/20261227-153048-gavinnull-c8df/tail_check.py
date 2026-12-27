"""Effect of the e=0.999 truncation choice, paired by seed (same U and same orientation/phase draws).
Variants: clip min(x,0.999) [2d28], rescale 0.999*x [9934 thermal999/uniform999], full (cap 1-1e-9).
Phases: 'mean' = uniform in time, 'true' = true anomaly uniform (negative control)."""
import numpy as np
from u_check import orbit_states, observe_and_invert

N = 10 ** 6
SEEDS = range(101, 109)
VAR = {"clip": lambda x: np.minimum(x, 0.999),
       "rescale": lambda x: 0.999 * x,
       "full": lambda x: np.minimum(x, 1 - 1e-9)}
BASE = {"thermal": np.sqrt, "uniform": lambda U: U}
se = lambda x: np.std(x, ddof=1) / np.sqrt(len(x))
for base, phase, variants in [("thermal", "mean", ["clip", "rescale", "full"]),
                              ("uniform", "mean", ["clip", "rescale"]),
                              ("thermal", "true", ["clip", "rescale", "full"])]:
    res = {}
    for v in variants:
        rows = []
        for seed in SEEDS:
            r = np.random.default_rng(seed)
            e = VAR[v](BASE[base](r.uniform(0, 1, N)))
            pos, vel, _ = orbit_states(r, N, e, np.ones(N), np.ones(N), phase=phase)
            u = observe_and_invert(pos, vel, np.ones(N), np.ones(N), np.ones(N))
            rows.append([np.median(u), np.mean(u > 1), np.mean(u > 1.2)])
        res[v] = np.array(rows)
    print(f"== {base} e, phase={phase}, {len(SEEDS)} seeds x N={N}; columns: median frac>1 frac>1.2")
    for v in variants:
        x = res[v]
        print(f"{v:8s} mean+-SE   " + "  ".join(f"{x[:, j].mean():.5f}+-{se(x[:, j]):.5f}" for j in range(3)))
    for v in variants[1:]:
        dx = res[v] - res["clip"]
        print(f"{v}-clip paired " + "  ".join(f"{dx[:, j].mean():+.6f}+-{se(dx[:, j]):.6f}"
                                            f" ({dx[:, j].mean() / se(dx[:, j]):+.1f} SE)" for j in range(3)))
        print(f"  per-seed d(frac>1.2) x1e6: {np.round(dx[:, 2] * 1e6).astype(int).tolist()}")
