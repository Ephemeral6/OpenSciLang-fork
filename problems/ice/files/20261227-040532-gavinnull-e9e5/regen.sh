#!/bin/bash
# rerun the TIP4P/Ice ice-start MC run at 120 K, seed 2 (same arguments as runall.sh), then quench its 5 snapshots
# and save the quenched coordinates (snapshot 4 is tip4p-ice-n90-mc120-core8.xyz)
mkdir -p regen
./mc tip4p-ice tip4p-ice-n90-ice.xyz 120 2 30000 300000 100 5 regen/tip4p-ice-n90-ice-T120-s2 > regen/tip4p-ice-n90-ice-T120-s2.out
QUENCH_SAVE=regen/quenched.xyz python quench.py water.py tip4p-ice -5238.2649 regen/tip4p-ice-n90-ice-T120-s2.snap.xyz > regen/quench.txt
tail -n 272 regen/quenched.xyz > regen/tip4p-ice-n90-mc120-core8.xyz
