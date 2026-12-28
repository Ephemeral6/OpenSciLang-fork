"""Record's finite-change profile (finite_change.txt data): bottom +0.6%, upper <=0.594% up to 1000 km."""
import numpy as np
from anal import layer_int, R_CMB
from love import Model, love

OM = 2 * np.pi * 1.93227362 / 86400.0
e = [0, 100, 367, 684, 918, 1000]
p = [0.6, -0.591327234270755159, 0.589334987687354577, -0.589390193994579331, 0.594028448041437745]
sh = [(R_CMB + a, R_CMB + b, 1 + q / 100) for a, b, q in zip(e[:-1], e[1:], p)]
r0 = love(Model(), omega_si=OM)
r1 = love(Model(sh, 'fv'), omega_si=OM)
dM = sum(q / 100 * 4 * np.pi * layer_int(R_CMB + a, R_CMB + b, 2) for a, b, q in zip(e[:-1], e[1:], p))
dC = sum(q / 100 * 8 * np.pi / 3 * layer_int(R_CMB + a, R_CMB + b, 4) for a, b, q in zip(e[:-1], e[1:], p))
M = 4 * np.pi * layer_int(0, 6371, 2)
C = 8 * np.pi / 3 * layer_int(0, 6371, 4)
rb = love(Model(sh[:1], 'fv'), omega_si=OM)
print('dh=%.3e dk=%.3e dl=%.3e relmass=%.2e relMoI=%.2e | bottom-only dh=%.3e dk=%.3e' % (
    r1['h'] - r0['h'], r1['k'] - r0['k'], r1['l'] - r0['l'], dM / M, dC / C, rb['h'] - r0['h'], rb['k'] - r0['k']))
