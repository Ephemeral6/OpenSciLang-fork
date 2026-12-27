# Paired crossing counts for section (1) of plx_extra.py at d=25 pc (same RNG stream, seed 303).
# Importing plx_extra re-runs it (reproduces out_extra.txt); d=25 is then redone with up/down counts.
# Excess D = I(u_own>1) - I(u_none>1); Var(D) = P(D!=0) - E[D]^2 (not a Bernoulli p(1-p)).
# Usage: python cross_se.py   (needs plxcheck.py and plx_extra.py alongside)
import sys
import numpy as np
sys.argv = ['plx_extra.py', '4e6', '303']
import plx_extra as X  # noqa: E402

rng = np.random.default_rng(303)
S = X.prep(25, rng)
uNb = S['uN'] > 1
N = S['n']
for sg in [0.01, 0.02, 0.05, 0.1]:
    p1 = S['plx1'] + sg * rng.standard_normal(N); p2 = S['plx2'] + sg * rng.standard_normal(N)
    dd1 = 1000 * X.PC / p1; dd2 = 1000 * X.PC / p2
    u = np.linalg.norm(S['P'](dd2[:, None] * S['mu2'] - dd1[:, None] * S['mu1'] - S['Eeq']), axis=1) / S['vc']
    ub = u > 1
    up = int(np.sum(ub & ~uNb)); dn = int(np.sum(~ub & uNb))
    m = (up - dn) / N
    se = np.sqrt(((up + dn) / N - m**2) / N)
    print(f'd=25 sig={sg} N={N} up={up} down={dn} excess={m:.5f} se_paired={se:.6f} se_naive={np.sqrt(m*(1-m)/N):.6f}')
