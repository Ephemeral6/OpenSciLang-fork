"""Extract the columns needed for the eta audit from El-Badry, Rix & Heintz (2021),
Zenodo record 4435257, all_columns_catalog.fits.gz (MD5 9644d53f056758fb2ab1d3d04a45e25d).
Usage: python extract.py CATALOG.fits.gz OUT.npz
"""
import sys
import numpy as np
from astropy.io import fits

COLS = ['source_id1', 'source_id2', 'parallax1', 'parallax2', 'parallax_error1', 'parallax_error2',
        'parallax_over_error1', 'parallax_over_error2', 'phot_g_mean_mag1', 'phot_g_mean_mag2',
        'ruwe1', 'ruwe2', 'astrometric_params_solved1', 'astrometric_params_solved2',
        'pairdistance', 'sep_AU', 'R_chance_align']

with fits.open(sys.argv[1], memmap=False) as h:
    d = h[1].data
    names = d.columns.names
    print('n_rows', len(d), 'n_cols', len(names))
    print('matching', [c for c in names if any(k in c.lower() for k in ('parallax', 'sep', 'chance', 'pair', 'ruwe', 'solved'))])
    out = {c: np.asarray(d[c]) for c in COLS}
    print('units', {c: h[1].columns[c].unit for c in COLS})
np.savez(sys.argv[2], **out)
