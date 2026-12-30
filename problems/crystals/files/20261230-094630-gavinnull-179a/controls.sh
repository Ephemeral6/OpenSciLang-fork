# run in the attachment directory (needs sympy, mpmath, python-flint)
P=python3
(
echo "### negative control 1: cert_N4_s18_25 used for N=5"
$P cert_sep.py cert_N4_s18_25.json 5 18/25 | tail -4
$P check2.py cert_N4_s18_25.json 5 18/25
echo "### negative control 2: cert_N3_s147_200 used for s0=3/4"
$P cert_sep.py cert_N3_s147_200.json 3 3/4 | tail -2
$P check2.py cert_N3_s147_200.json 3 3/4
echo "### negative control 3: perturbed cert_N3_s18_25"
$P negctl.py cert_N3_s18_25.json
for f in neg_c2.json neg_lead.json; do echo "-- $f"; $P cert_sep.py $f | tail -5; $P check2.py $f; done
echo "### control 4: Bai f (beta=2, k=3..14)"
$P check2.py bai_f.json 2 18/25
$P check2.py bai_f.json 3 18/25
$P check2.py bai_f.json 3 6977/10000
) > controls_out.txt 2>&1
timeout 900 $P control_ft.py cert_N3_s18_25.json > control_ft_out.txt 2>&1
