"""Small independent basin-hopping control (TIP4P) using myrig.py.
usage: python mybh.py CODEDIR START.xyz ice|noice SEED SECONDS OUT.xyz
moves: 50% rotate 1-2 random molecules about O by 60-180 deg; 50% move one of the 20% least-bound molecules
next to a random low-coordinated molecule (O-O 2.8 A, random orientation). Relax (gtol 1e-3), reject
disconnected (O-O 4 A) or O-O < 2.3 A structures and those violating the ice-core condition, Metropolis kT 2.5.
"""
import sys, time, numpy as np
sys.path.insert(0, sys.argv[1])
import myrig
start, kind, seed, secs, out = sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(seed)
W, model, _ = myrig.read_xyz(start)
n = len(W)


def rand_rot():
    v = rng.normal(size=3); return myrig.rotm(v / np.linalg.norm(v) * rng.uniform(0, np.pi))


def ok(W):
    O = W[:, 0]; D = np.linalg.norm(O[:, None] - O[None], axis=2); np.fill_diagonal(D, np.inf)
    if D.min() < 2.3: return False
    A = D < 4.0; seen = {0}; st = [0]
    while st:
        i = st.pop()
        for j in np.nonzero(A[i])[0]:
            if j not in seen: seen.add(j); st.append(j)
    if len(seen) < n: return False
    core = myrig.chill(W)[0]
    return core >= 10 if kind == "ice" else core < 10


def pair_energy_per_mol(W):
    # binding of each molecule = sum of its pair energies (finite differences of total not needed: use site sums)
    q, d, A, C = myrig.MODELS[model]
    M, _ = myrig.sites(W, d)
    P = np.stack([W[:, 1], W[:, 2], M], 1); Q = np.array([q, q, -2 * q])
    e = np.zeros(n)
    for i in range(n):
        dd = np.linalg.norm(P[i][:, None, None, :] - P[None, :, :, :], axis=-1)  # (3, n, 3)
        dd[:, i, :] = np.inf
        ec = myrig.COUL * np.sum(Q[:, None, None] * Q[None, None, :] / dd)
        R = np.linalg.norm(W[:, 0] - W[i, 0], axis=1); R[i] = np.inf
        e[i] = ec + np.sum(A / R**12 - C / R**6)
    return e


W, E, _ = myrig.relax(W, model, gtol=1e-3)
assert ok(W), "start violates constraints"
best, Ebest = W.copy(), E
cur, Ecur = W.copy(), E
t0 = time.time(); step = acc = 0; log = [f"start {start} kind={kind} seed={seed} E0={E:.4f}"]
while time.time() - t0 < secs:
    step += 1
    T = cur.copy()
    if rng.random() < 0.5:
        for i in rng.choice(n, size=rng.integers(1, 3), replace=False):
            ax = rng.normal(size=3); ax /= np.linalg.norm(ax)
            R = myrig.rotm(ax * np.radians(rng.uniform(60, 180)))
            T[i] = T[i, 0] + (T[i] - T[i, 0]) @ R.T
        mv = "rot"
    else:
        e = pair_energy_per_mol(T)
        weak = np.argsort(e)[-max(1, n // 5):]
        i = rng.choice(weak)
        O = T[:, 0]; D = np.linalg.norm(O[:, None] - O[None], axis=2); np.fill_diagonal(D, np.inf)
        cn = (D < 3.3).sum(1); low = [j for j in np.argsort(cn)[:n // 4] if j != i]
        placed = False
        for _ in range(50):
            j = rng.choice(low); v = rng.normal(size=3); v /= np.linalg.norm(v)
            newO = O[j] + 2.8 * v
            dist = np.linalg.norm(np.delete(O, i, 0) - newO, axis=1)
            if dist.min() > 2.5:
                placed = True; break
        if not placed: continue
        T[i] = newO + (T[i] - T[i, 0]) @ rand_rot().T
        mv = "surf"
    T, Et, _ = myrig.relax(T, model, gtol=1e-3)
    if not ok(T): continue
    if Et < Ecur or rng.random() < np.exp(-(Et - Ecur) / 2.5):
        cur, Ecur = T, Et; acc += 1
        if Et < Ebest - 1e-4:
            best, Ebest = T.copy(), Et; log.append(f"step {step} {mv} new best {Et:.4f}")
Wf, Ef, _ = myrig.relax(best, model, gtol=1e-7)
core = myrig.chill(Wf)[0]
log.append(f"end steps={step} accepted={acc} best_final={Ef:.4f} core={core} dE_vs_start={Ef - E:.4f}")
print("\n".join(log))
with open(out, "w") as f:
    f.write(f"{3 * n}\nmodel={model} n={n} E={Ef:.6f} kJ/mol core={core} (mybh.py)\n")
    for w in Wf:
        for s, p in zip("OHH", w): f.write(f"{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n")
