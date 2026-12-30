"""Print the constants used by lat.py (tail constants, error bounds, Ewald constants)."""
import lat
import ia
print('TAIL3 =', lat.TAIL3, ' TAIL6 =', lat.tail_const(6))
print('RHO_EXP =', float(ia.RHO_EXP), ' EPS_T =', float(lat.EPS_T), ' ETA_F =', lat.ETA_F, ' NTERM =', lat.NTERM)
print('C3 in', lat.C3, ' h3 in', lat.H3)
print('C6 in', lat.C6, ' h6 in', lat.H6)
