from rig import *
import random
G = group(); print('group size', len(G))
for (w, R) in G:
    for _ in range(20):
        b = (random.randint(-5,5), random.randint(-5,5), random.randint(-5,5))
        b2 = apply_word(w, b)
        X = xvec(*b); X2 = xvec(*b2)
        RX = [sum((R[i][j]*X[j] for j in range(3)), arb(0)) for i in range(3)]
        assert all(abs(float((RX[i]-X2[i]).mid())) < 1e-20 for i in range(3)), (w, b)
print('label action matches matrices')