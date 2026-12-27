"""Compare my transcription of PyAutoGalaxy 2024.1.27.4 PowerLaw.deflections_yx_2d_from (read, not run)
with the deflection obtained by integrating Eq. (18)/(11) (epl_cc.alpha).  Profile frame, centre 0.
Run: python code_vs_eq18.py  (needs epl_cc.py in the same directory)."""
import numpy as np
from scipy import special
from epl_cc import alpha


def alpha_code(x, y, RE, q, g):
    slope = g - 1.0
    er = 2.0 / (q**-0.5 + q**0.5) * RE
    factor = (1.0 - q) / (1.0 + q)
    b = er * np.sqrt(q)
    angle = np.arctan2(y, q * x)
    R = np.sqrt(q**2 * x**2 + y**2)
    z = np.cos(angle) + 1j * np.sin(angle)
    c = 2.0 * b / (1.0 + q) * (b / R)**(slope - 1.0) * z * special.hyp2f1(1.0, 0.5 * slope, 2.0 - 0.5 * slope, -factor * z**2)
    resc = ((1.0 + q) / 2.0)**(slope - 1)
    return c.real * resc, c.imag * resc


rng = np.random.default_rng(1)
x = rng.uniform(-2.5, 2.5, 300); y = rng.uniform(-2.5, 2.5, 300)
for RE, q, g in [(1.2, 0.8, 2.1), (1.0, 0.77, 1.9), (1.1, 0.75, 2.0), (1.0, 0.5, 2.2), (1.0, 0.5, 1.8), (1.0, 0.3, 2.0)]:
    ax, ay = alpha(x, y, RE, q, g); bx, by = alpha_code(x, y, RE, q, g)
    rel = np.max(np.hypot(ax - bx, ay - by) / np.hypot(ax, ay))
    print(f"RE={RE} q={q} g={g}: max |alpha_code - alpha_Eq18| / |alpha| = {rel:.2e}")
