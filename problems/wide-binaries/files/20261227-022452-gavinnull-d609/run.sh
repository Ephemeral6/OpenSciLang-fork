# Rerun of this verification. Python 3.12, mpmath 1.3 (interval context iv), astropy 8 only for extraction.
# Run in an empty work directory that contains these scripts plus, from the record under review,
# sample.csv and results.csv (problems/wide-binaries/files/wide-orbit-feasibility/).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# 1. primary table (1419826533 bytes, MD5 9644d53f056758fb2ab1d3d04a45e25d), re-read the 4762 listed rows
wget -O all_columns_catalog.fits.gz https://zenodo.org/records/4435257/files/all_columns_catalog.fits.gz
md5sum all_columns_catalog.fits.gz
python3 -I extract_mine.py all_columns_catalog.fits.gz sample.csv mine_sample.csv
tr -d '\r' < mine_sample.csv | cmp - sample.csv && echo IDENTICAL
# 2. seven settings (R, lambda, V km/s; inf = mean radial velocity unrestricted)
python3 -I feas.py mine_sample.csv out_r3.json     --R 3 --lam 1   --V 50  --procs 16 --limit 60000
python3 -I feas.py mine_sample.csv out_r3plus.json --R 3 --lam 1.1 --V 50  --procs 16 --limit 60000
python3 -I feas.py mine_sample.csv out_r5.json     --R 5 --lam 1   --V 50  --procs 16 --limit 60000
python3 -I feas.py mine_sample.csv out_main.json   --R 5 --lam 1.1 --V 50  --procs 16 --limit 60000
python3 -I feas.py mine_sample.csv out_r8.json     --R 8 --lam 1   --V 50  --procs 16 --limit 60000
python3 -I feas.py mine_sample.csv out_r8plus.json --R 8 --lam 1.1 --V 50  --procs 16 --limit 60000
python3 -I feas.py mine_sample.csv out_free.json   --R 5 --lam 1.1 --V inf --procs 16 --limit 60000
# 3. negative controls (row lists are printed in output.txt)
python3 -I wcontrol.py mine_sample.csv out_main.json
python3 -I feas.py mine_sample.csv ctl_rot.json     --rows "$NROWS" --control rot    --limit 3000
python3 -I feas.py mine_sample.csv ctl_soundW.json  --rows "$WROWS" --nowit          --limit 3000
python3 -I feas.py mine_sample.csv ctl_brokenW.json --rows "$WROWS" --nowit --control broken --limit 3000
python3 -I lamscan.py mine_sample.csv lamscan.json 5 50 "$NROWS"
# 4. tables
python3 -I summarize.py results.csv decisions.csv
