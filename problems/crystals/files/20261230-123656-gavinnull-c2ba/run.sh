#!/bin/sh
# Commands used for this record (remote Linux server, CPU only).
# assembly_check.py needs numpy and problems/crystals/tools/crystal.py in the same directory.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python3}
$PY assembly_check.py exact > exact_out.txt
$PY assembly_check.py route 4000 7 12 > route_main.txt
$PY assembly_check.py route 600 8 12 skip > route_neg.txt
# Replays of published certificates (programs and inputs copied unchanged from the
# attachments of ab57, 179a, ce06, e2e9, eaa3 into replay/<id>/):
( cd replay/ab57 && $PY sep_check.py ) > replay_ab57.txt
( cd replay/179a && $PY cert_sep.py cert_N2_s19_25.json && $PY check2.py cert_N2_s19_25.json ) > replay_179a.txt
( cd replay/ce06 && $PY twogap_cert.py ) > replay_ce06.txt
( cd replay/e2e9 && $PY abab_support.py 64 ) > replay_e2e9.txt
( cd replay/eaa3 && $PY compact_exact.py tall 16 4 && $PY compact_exact.py wide 28 ) > replay_eaa3.txt
