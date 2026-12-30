#!/bin/sh
# commands used (python-flint 0.9.0, mpmath 1.3.0, numpy 2.5.5, scipy 1.18.1)
python3 mixcert.py all > out_all.txt          # rigorous checks (C), concavity, (G1), pure branches, negative controls
python3 conc_scan.py > out_conc_scan.txt      # concavity check for smaller lower gap bounds
python3 words.py 10 3 300 40 > out_words.txt  # exact combinatorics of pressure.md section 3
python3 control.py 200 > out_control.txt      # floating-point end-to-end control (not a proof)
