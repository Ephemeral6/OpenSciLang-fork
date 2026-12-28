import numpy as np
from lamb_scale import y_np
freqs = [110e3 + 10e3 * i for i in range(10)]
yr = np.array([y_np(f, 6350.0, 3100.0, 1.00e-3) for f in freqs])
yt = np.array([y_np(f, 6418.44, 3121.98, 1.01e-3) for f in freqs])
print("Table1 solution vs reference: max|dy| =", f"{np.max(np.abs(yt - yr)):.5e}", "at f =", freqs[int(np.argmax(np.abs(yt - yr)))])
print("cL/h with h in [1.005,1.015]:", f"{6418.44/1.015/6350-1:+.3%}", f"{6418.44/1.005/6350-1:+.3%}")
print("Table2 cL/h:", f"{6876.13/0.97:.2f}", f"dev {6876.13/0.97/6718.75-1:+.2%}",
      f"range {6876.13/0.975/6718.75-1:+.2%}..{6876.13/0.965/6718.75-1:+.2%}")
