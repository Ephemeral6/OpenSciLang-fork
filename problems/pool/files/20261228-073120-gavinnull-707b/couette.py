# Plane Couette u=(U y/h,0,0), 0<y<h, periodic in x (Lx) and z (Lz); inputs as listed in the record's test C.
from fractions import Fraction as F
U, h, Lx, Lz, nu = F(2), F(1, 2), F(3), F(5), F(1, 10)
grad2 = (U / h) ** 2 * Lx * Lz * h            # ||grad u||^2 = int (du/dy)^2
visc = nu * grad2                              # d/dt(1/2||u||^2) viscous sink
# boundary term nu * int_dOmega (d_n u).u: y=h has n=+e_y, u=U; y=0 has u=0; pressure const; u.n=0
bwork = nu * (U / h) * U * Lx * Lz
print("nu||grad u||^2 =", visc, " boundary work =", bwork, " steady balance 0 = -visc + bwork:", -visc + bwork == 0)
