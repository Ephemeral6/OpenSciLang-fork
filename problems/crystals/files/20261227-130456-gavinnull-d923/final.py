import sys, json, numpy as np
sys.path.insert(0, '.')
from ljsearch import *
HCP = -8.611070459371386  # reference value quoted in the topic (lj-four), used only for the difference column
for f in sys.argv[1:]:
    for d in json.load(open(f)):
        L, s = np.array(d['L']), np.array(d['s'])
        E = best_scale_energy_smooth(L, s, 14, 28)
        print('%s  hits %5d  polished(10,20) %.10f  final(14,28) %.12f  minus HCP %+.4e' % (f, d['count'], d['E'], E, E - HCP), flush=True)
