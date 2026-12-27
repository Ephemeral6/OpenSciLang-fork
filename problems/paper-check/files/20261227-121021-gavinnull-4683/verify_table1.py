"""Independent check of Table 1 (SPEI rows) in Jamro et al. 2019, Appl. Sci. 9, 4588.
Values transcribed from the publisher HTML table (Table 1, SPEI rows)."""
import numpy as np
from scipy.stats import norm

rows = {  # zone: (p, tau, sen)
    1: (5.05e-2, -2.84e-3, -9.91e-5),
    2: (2.08e-12, 1.12e-1, 3.87e-4),
    3: (1.15e-18, 1.54e-1, 4.72e-4),
    4: (7.32e-18, -1.49e-1, -4.96e-4),
    5: (8.72e-5, -3.83e-2, -1.34e-4),
}
n = 114 * 12  # 1902-2015 monthly (assumption; n not printed in paper)
sd_tau0 = np.sqrt(2 * (2 * n + 5) / (9 * n * (n - 1)))  # unmodified MK, no ties
print(f"n={n}  unmodified sd(tau)={sd_tau0:.5f}  theory Sen/tau (sigma=1) = {3*np.sqrt(np.pi)/n:.3e}")
print("zone  Sen/tau     Z_from_p   tau/Z(implied sd)  ratio_to_unmod  Z_unmod  p_unmod")
for z, (p, tau, sen) in rows.items():
    Zp = norm.isf(p / 2)
    sd_impl = abs(tau) / Zp
    Zu = tau / sd_tau0
    print(f"{z}   {sen/tau:9.3e}   {Zp:7.3f}    {sd_impl:9.5f}       {sd_impl/sd_tau0:6.3f}   {Zu:7.2f}  {2*norm.sf(abs(Zu)):.3g}")
tau_alt = -2.84e-2
Zu = tau_alt / sd_tau0
print(f"zone1 with tau=-2.84e-2: Sen/tau={rows[1][2]/tau_alt:.3e}, implied sd={abs(tau_alt)/norm.isf(rows[1][0]/2):.5f}, "
      f"Z_unmod={Zu:.2f}, p_unmod={2*norm.sf(abs(Zu)):.3f}")

# Monte Carlo control: SPEI-3-like series (3-month moving mean of white noise, rescaled to sd 1)
rng = np.random.default_rng(12345)
def mk_tau_sen(x):
    n = len(x); i, j = np.triu_indices(n, 1)
    d = x[j] - x[i]
    tau = np.sign(d).sum() / (n * (n - 1) / 2)
    sen = np.median(d / (j - i))
    return tau, sen
for b in (4.7e-4, -1.0e-4, 0.0):
    r = []
    for _ in range(5):
        w = rng.standard_normal(n + 2)
        e = np.convolve(w, np.ones(3) / 3, "valid"); e /= e.std()
        x = b * np.arange(n) + e
        t, s = mk_tau_sen(x)
        r.append((t, s))
    r = np.array(r)
    print(f"MC b={b:+.1e}: mean tau={r[:,0].mean():+.4f} sd={r[:,0].std():.4f}  mean Sen={r[:,1].mean():+.3e}  "
          f"Sen/tau(means)={(r[:,1].mean()/r[:,0].mean()) if b else float('nan'):.3e}")
