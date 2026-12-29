import numpy as np
from bnb import upperF
x = np.array([[1, 1, .5, .5, .5], [1, 1, 0, .5, .5], [1.2, 1.5, .1, .2, .3]])
print(upperF(x, x))
for w in [1e-4, 1e-3, 1e-2]:
    print(w, upperF(x - w, x + w))
