#!/bin/sh
# Rerun the structural checks and write a compact output file.
# Inputs (downloaded beforehand into dl/):
#   ohm_tg.xml  = https://textgridlab.org/1.0/tgcrud-public/rest/textgrid:4bpj1.0/data
#   en_N.txt    = https://en.wikisource.org/w/index.php?title=Page:Scientific_Memoirs,_Vol._2_(1841).djvu/N&action=raw
cd ~/osl-work/vf30b89 || exit 1
PY=~/osl-work/venv/bin/python
{
  echo "## tei_checks.py dl/ohm_tg.xml"
  $PY -I tei_checks.py dl/ohm_tg.xml
  echo
  echo "## pages.py dl/ohm_tg.xml grep (page label | context)"
  $PY -I pages.py dl/ohm_tg.xml grep 'stellt also S|wo S die|wo L die|von hier an|homogenen Theile|unendlich gro'
  echo
  echo "## sha256 of Wikisource action=raw pages (djvu index = printed page + 12)"
  (cd dl && sha256sum en_427.txt en_428.txt en_489.txt en_490.txt)
} > check_output.txt
wc -c check_output.txt
