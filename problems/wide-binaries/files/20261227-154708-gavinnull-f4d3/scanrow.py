# Rows of the cut.py "scan" set, run individually.  Usage: python scanrow.py gamma thr
import sys
import mpmath as mp
from cut import row

r = row((float(sys.argv[1]), float(sys.argv[2])))
print(r[0], r[1], mp.nstr(r[2], 12), mp.nstr(r[3], 12), mp.nstr(r[4], 9),
      mp.nstr(r[5], 12), mp.nstr(r[6], 7), r[7], r[8], flush=True)