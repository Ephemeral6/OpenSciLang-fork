"""Finite-difference check of myrig.py forces on a perturbed structure (positive control for the gradient)."""
import sys, numpy as np
sys.path.insert(0, sys.argv[1])
import myrig
W, model, _ = myrig.read_xyz(sys.argv[2])
rng = np.random.default_rng(1)
for i in range(len(W)):  # random rigid moves, so the structure is off the minimum but molecules stay rigid
    W[i] = W[i, 0] + rng.normal(0, 0.05, 3) + (W[i] - W[i, 0]) @ myrig.rotm(rng.normal(0, 0.1, 3)).T
# derivative of E along a rigid rotation of molecule 0 vs torque (tests the rigid-body gradient used in relax)
for m in ("tip4p", "tip4p-2005", "tip4p-ice"):
    E, F = myrig.energy_forces(W, m)
    h = 1e-5; err = 0
    fnet = F.sum(axis=1)
    for (i, k) in [(0, 0), (3, 2), (7, 1), (11, 2), (15, 0)]:  # whole-molecule translations
        Wp = W.copy(); Wp[i, :, k] += h; Wm = W.copy(); Wm[i, :, k] -= h
        fd = -(myrig.energy_forces(Wp, m)[0] - myrig.energy_forces(Wm, m)[0]) / (2 * h)
        err = max(err, abs(fd - fnet[i, k]))
    f, t = myrig.rigid_grad(W, F); terr = 0
    for i in (0, 5):
        for k in range(3):
            w = np.zeros(3); w[k] = h
            Wp = W.copy(); Wp[i] = W[i, 0] + (W[i] - W[i, 0]) @ myrig.rotm(w).T
            Wm = W.copy(); Wm[i] = W[i, 0] + (W[i] - W[i, 0]) @ myrig.rotm(-w).T
            fd = -(myrig.energy_forces(Wp, m)[0] - myrig.energy_forces(Wm, m)[0]) / (2 * h)
            terr = max(terr, abs(fd - t[i, k]))
    print(m, "E", round(E, 4), "max |F_fd - F| (5 molecule translations):", f"{err:.2e}", "max |tau_fd - tau|:", f"{terr:.2e}")
