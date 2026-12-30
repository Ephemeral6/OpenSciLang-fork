#!/bin/sh
# lattice with no feasible 3-atom configuration among 20000 random ones; decoupled bounds there
python3 dbg.py 1.57313 1.63925 0.01223 0.98131 0.22673 1.26197
./pnum eval 1.57313 1.63925 0.01223 0.98131 0.22673 1.26197
python3 plp.py 1 1.57313 1.63925 0.01223 0.98131 0.22673 1.26197 | tail -1
