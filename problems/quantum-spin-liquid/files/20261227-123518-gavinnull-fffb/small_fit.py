import math
import numpy as np

# Neel Delta(eps) at eps = 1e-2 ... 1e-6 (half decades), level-9 values from out.txt
L = np.log(10.0 ** np.arange(2, 6.01, 0.5))
D = np.array([1.6005665584, 2.3492076005, 3.2412881412, 4.2722622027, 5.4396556503,
              6.7422698260, 8.1795664011, 9.7513161067, 11.4574250460])
c = np.polyfit(L, D, 2)
print("quadratic fit on eps in [1e-6,1e-2]:", c)
print("its extrapolation to eps=1e-12 minus computed 42.4064512253:", np.polyval(c, math.log(1e12)) - 42.4064512253)
pi = math.pi
for S in (0.5, 2.0):
    gn = 0.5 - 4 * math.exp(-pi * math.sqrt(2 * (S + 0.25)))   # ln^2(4/eps)/(2pi^2) - 1/4 = S
    gc = 0.5 + 4 * math.exp(-2 * pi * (S + 0.5))                # ln(4/eps)/(2pi) - 1/2 = S
    print(f"S={S}: zeros from closed-form asymptotics: Neel {gn:.7f}, collinear {gc:.9f}")
