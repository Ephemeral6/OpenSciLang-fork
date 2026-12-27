export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
timeout 3600 python dual_dense.py 14 0.02 1.0 s14.json 65:0.002,150:0.02 1 470
python make_cert.py s14.json cert-R14.json && python verify_dual.py cert-R14.json --procs 4
