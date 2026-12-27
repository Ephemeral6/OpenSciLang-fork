#!/bin/bash
# Stream each shell file: SHA-256 of the compressed stream + reduction; the field is never stored on disk.
# Run in an empty directory containing reduce.py; PY = Python with numpy.
set -o pipefail
PY=${PY:-python3}
BASE=https://newton.dma.uniroma1.it/pipe
mkdir -p npz prof
for re in 500 1140 2000 3000 6000 12000; do
  curl -sf -o prof/Pipe_profiles_Retau$re.dat $BASE/stat_new/Pipe_profiles_Retau$re.dat
done
sha256sum prof/*.dat > prof_sha.txt
run() { # name url dtype
  curl -sf "$2" | tee >(sha256sum > npz/$1.sha) | gunzip -c | $PY -I reduce.py $3 npz/$1.npz > npz/$1.log 2>&1
  echo "$1 exit $?" >> npz/status.txt
}
run B $BASE/planes/Retau500/Uz_wallparallel_yp9_Retau500.q.gz f4
run C $BASE/planes/Retau1140/Uz_wallparallel_yp9_Retau1140.q.gz f4
run D $BASE/planes/Retau2000/Uz_wallparallel_yp9_Retau2000.q.gz f4
run E $BASE/planes/Retau3000/Uz_wallparallel_yp9_Retau3000.q.gz f4
run F $BASE/planes/Retau6000/Uz_wallparallel_yp9_Retau6000.q.gz f4
run G $BASE/planes/Retau12000/Uz_wallparallel_yp8_Retau12000_00137.q.gz f8
# then: $PY -I analyze.py npz prof > analyze.log; $PY -I pooled.py npz > pooled.log
