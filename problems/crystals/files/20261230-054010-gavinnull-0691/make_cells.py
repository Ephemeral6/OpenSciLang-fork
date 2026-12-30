"""Write the control lattices of check_points.py as one-atom cells for crystal.py."""
import json
import os
import numpy as np
from check_points import PTS

os.makedirs('cells', exist_ok=True)
for k, x in PTS.items():
    x = np.round(np.array(x, float) * 2 ** 30) / 2 ** 30
    b, c, d, e, f = x
    G = np.array([[1, f, e], [f, b, d], [e, d, c]])
    L = np.linalg.cholesky(G)           # rows of L have Gram matrix G
    name = {'FCC (60 deg basis)': 'fcc60', 'FCC (1,1,0,1/2,1/2)': 'fcc_b', 'BCC': 'bcc', 'SC': 'sc',
            'rand A': 'randA', 'rand B': 'randB'}[k]
    cell = {"cell": [[repr(float(v)) for v in row] for row in L], "atoms": [["0", "0", "0"]]}
    with open(os.path.join('cells', name + '.json'), 'w') as fh:
        json.dump(cell, fh)
    print(name, x.tolist())
