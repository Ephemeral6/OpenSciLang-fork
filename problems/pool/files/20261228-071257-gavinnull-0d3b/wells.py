# Independent recomputation: Anastasio & Marchesiello, Vibration 2020, 3(2):132-148, Eqs.(2)-(4), Table 1, m from Sec. 2.
import itertools
import numpy as np
m = 0.26                                   # kg
k3, k2, k1, k0 = 7.35e5, 1.56e3, 550.0, 2.4  # N/m^3, N/m^2, N/m, N
def wells(k3, k2, k1, k0, m):
    r = np.roots([k3, k2, -k1, k0])          # K(z) = k3 z^3 + k2 z^2 - k1 z + k0 = 0
    r = np.sort(r.real[abs(r.imag) < 1e-12])
    U2 = 3*k3*r**2 + 2*k2*r - k1              # U''(z*) = K'(z*)
    f = np.sqrt(np.where(U2 > 0, U2, np.nan)/m)/(2*np.pi)
    return r, U2, f
r, U2, f = wells(k3, k2, k1, k0, m)
for name, z, u, ff in zip(["z-*", "z0*", "z+*"], r, U2, f):
    print(f"{name}: z = {z*1e3:+.4f} mm, U'' = {u:8.3f} N/m, f = {ff:.4f} Hz")
print("U(z+*) - U(z-*) [mJ]:", 1e3*np.diff([0.25*k3*z**4 + k2*z**3/3 - 0.5*k1*z**2 + k0*z for z in r[[0, 2]]])[0])
# Rounding sensitivity: each coefficient perturbed by half a unit in its last printed digit
half = dict(k3=0.005e5, k2=0.005e3, k1=0.5, k0=0.05, m=0.005)
lo = [np.inf, np.inf]; hi = [-np.inf, -np.inf]
for s in itertools.product([-1, 0, 1], repeat=5):
    _, _, ff = wells(k3+s[0]*half['k3'], k2+s[1]*half['k2'], k1+s[2]*half['k1'], k0+s[3]*half['k0'], m+s[4]*half['m'])
    for j, idx in enumerate([0, 2]):
        lo[j] = min(lo[j], ff[idx]); hi[j] = max(hi[j], ff[idx])
print(f"rounding box: f- in [{lo[0]:.3f}, {hi[0]:.3f}] Hz, f+ in [{lo[1]:.3f}, {hi[1]:.3f}] Hz")
# Controls
print("control k2=k0=0 (symmetric Duffing): f =", wells(k3, 0.0, k1, 0.0, m)[2][[0, 2]], "expected", np.sqrt(2*k1/m)/(2*np.pi))
print("negative control (sign of k0 flipped): f(z-*), f(z+*) =", wells(k3, k2, k1, -k0, m)[2][[0, 2]])
print("9 Hz vs wells: f-/9 = %.4f, f+/9 = %.4f, 9-f+ = %.4f Hz, f- - 9 = %.4f Hz" % (f[0]/9, f[2]/9, 9-f[2], f[0]-9))
