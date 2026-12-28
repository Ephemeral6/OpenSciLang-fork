import sys
import numpy as np
import netCDF4
ds = netCDF4.Dataset(sys.argv[1] + "/berkeley_LatLong1.nc")
t = np.asarray(ds.variables["time"][:])
lat = np.asarray(ds.variables["latitude"][:], float)
w = np.cos(np.radians(lat))[:, None] * np.ones((1, len(ds.variables["longitude"])))
for y in (1850, 1900, 2024):
    idx = np.where(np.floor(t) == y)[0]
    x = np.ma.masked_invalid(ds.variables["temperature"][idx[0]:idx[-1] + 1])
    v = ~np.ma.getmaskarray(x)
    print(y, "area-weighted coverage (mean of 12 months):", round(float((v * w).sum(axis=(1, 2)).mean() / w.sum()), 3),
          "cell-count coverage:", round(float(v.mean()), 3))
