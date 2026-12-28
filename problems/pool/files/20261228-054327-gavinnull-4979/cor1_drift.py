# Corollary I with a prior velocity u: where does the completed parallelogram vertex land?
# Impulses M and N at A (t=0) give velocity increments vM, vN; uniform motion afterwards (Law I).
import random
import sympy as sp

t = sp.symbols("t", positive=True)
A = sp.Matrix(sp.symbols("Ax Ay"))
u = sp.Matrix(sp.symbols("ux uy"))
vM = sp.Matrix(sp.symbols("vMx vMy"))
vN = sp.Matrix(sp.symbols("vNx vNy"))

true_pos = A + (u + vM + vN) * t                   # both impulses, velocities compose (Law II)
# Reading 1: AB, AC = actual single-force paths in the lab frame (include the drift u*t)
B1, C1 = A + (u + vM) * t, A + (u + vN) * t
D1 = B1 + C1 - A
print("reading 1  D - true =", list(sp.simplify(D1 - true_pos)))
# Reading 2: AB, AC = displacement due to each force alone, plotted in the lab frame
B2, C2 = A + vM * t, A + vN * t
D2 = B2 + C2 - A
print("reading 2  true - D =", list(sp.simplify(true_pos - D2)))
# Reading 3: reading 2 in the frame co-moving with u (subtract u*t from the true position)
print("reading 3  (true - u t) - D =", list(sp.simplify(true_pos - u * t - D2)))

# numeric check with random vectors, plus u = 0 control
rnd = random.Random(1)
worst = [0.0, 0.0, 0.0]
for k in range(10000):
    vals = {s: rnd.uniform(-10, 10) for s in list(A) + list(u) + list(vM) + list(vN)}
    if k == 0:
        vals.update({u[0]: 0.0, u[1]: 0.0})
    vals[t] = rnd.uniform(0.01, 5)
    ut = (u * t).subs(vals)
    e1 = (D1 - true_pos).subs(vals) - ut
    e2 = (true_pos - D2).subs(vals) - ut
    e3 = (true_pos - u * t - D2).subs(vals)
    for i, e in enumerate((e1, e2, e3)):
        worst[i] = max(worst[i], max(abs(float(x)) for x in e))
    if k == 0:
        print("control u=0: |D1-true| =", max(abs(float(x)) for x in (D1 - true_pos).subs(vals)),
              " |true-D2| =", max(abs(float(x)) for x in (true_pos - D2).subs(vals)))
print("max |offset - u t| over 10000 random cases (readings 1, 2) and |residual| (reading 3):", worst)
