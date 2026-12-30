#!/bin/sh
# Commands used for record 20261230-071026-gavinnull-eaa3 (each run as a separate background job).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -u compact.py wide > wide_out.txt
python3 -u compact.py tall > tall_out.txt
python3 -u compact.py wide --b0 0.94 --quiet > neg_wide_out.txt    # negative control (relaxed HCP, a=b=0.9434, inside the class)
python3 -u compact.py tall --h1 0.78 --quiet > neg_tall_out.txt    # negative control (HCP inside the class)
for b in 1.9 1.85 1.84 1.83 1.82 1.8 1.7 1.6; do python3 -u compact.py wide --b0 $b --quiet > thr_wide_$b.txt; done
for h in 1.2 1.1 1.0; do python3 -u compact.py tall --h1 $h --quiet > thr_tall_$h.txt; done
python3 -u compact_exact.py wide 28 > exact_wide_28.txt
python3 -u compact_exact.py wide 164 > exact_wide_164.txt
python3 -u compact_exact.py tall 16 4 > exact_tall_16_4.txt
python3 -u conv.py > conv_output.txt
python3 -u controls.py 1 3000 300 > controls_out.txt
