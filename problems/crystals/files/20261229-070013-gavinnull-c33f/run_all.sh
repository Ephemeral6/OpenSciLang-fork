# Reproduces the rigorous checks, negative and float controls, and the main SDP table of section 4 (not the shrink scans or the R_free=1 runs). Run in the attachment directory with cert_D60.json (from record 3e90) present.
# P: python with python-flint 0.9.0, numpy, cvxpy (Clarabel), mpmath.  SKIP_SDP=1 skips the float SDP table (~10 min).
P=${P:-python3}
export OMP_NUM_THREADS=1
echo "== reference energies"
$P cert_local2d.py ref fam_0.20.json
for f in "fam_0.18.json 1/4" "fam_0.19.json 1/10" "fam_0.20.json 1/25"; do
  set -- $f
  echo "== certificate $1, c'=$2"
  $P cert_local2d.py admiss $1
  $P cert_local2d.py analytic $1 60
  $P cert_local2d.py tail $1 60
  NPROC=${NPROC:-14} $P cert_local2d.py bloch $1 $2
done
echo "== negative controls (each must fail)"
$P mkneg.py
$P cert_local2d.py admiss neg_alpha.json | head -n 1
$P cert_local2d.py admiss neg_delta.json
$P cert_local2d.py point fam_0.20.json 1/10 0.01 56
$P cert_local2d.py point fam_0.20.json 1/25 0.01 56
echo "== float controls (not proof)"
$P control_local2d.py 0.2 0.038
echo "== LP certificate cert_D60 of 3e90: re-check, closed-form control, interval bounds, negative controls"
$P lpconc.py cert_D60.json recheck
$P lpconc.py cert_D60.json control | tail -n 3
$P lpconc.py cert_D60.json prove ivs.json | tail -n 8
$P lpconc.py cert_D60.json prove ivs_neg.json | tail -n 5
if [ -z "$SKIP_SDP" ]; then
  echo "== SDP search table (float, sampled; not proof)"
  export OMP_NUM_THREADS=2
  for R in 2.7 3.5; do
    for d in 0.16 0.17 0.18 0.19 0.20 0.21 0.22; do $P search2d.py $d $R 8 > sdp_${d}_${R}.txt & done; wait
  done
  head -qn 1 sdp_*.txt
fi
