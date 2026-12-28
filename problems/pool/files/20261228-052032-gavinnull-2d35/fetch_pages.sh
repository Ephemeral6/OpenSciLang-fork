#!/bin/bash
# Fetch the scan pages of Principia, Axiomata, Corollary I, that were read for this check,
# and print the Internet Archive OCR of each passage (OCR is only a locator; read the images).
# Usage: bash fetch_pages.sh OUTDIR   (needs curl; about 10 MB of JPEGs)
set -u
OUT=${1:-pages}; mkdir -p "$OUT"; cd "$OUT" || exit 1
UA="osl-verify/0.1"
# label  IA-identifier  leaf(s)
ITEMS="1687-BPL:philosophiaenatu00newt_0:30,31
1713-Florence:bub_gb_WB-sJ5j-ybIC:46
1726-Ghent:philosophinatur00cotegoog:54,55"
while IFS=: read -r label id leaves; do
  for n in ${leaves//,/ }; do
    curl -sL -A "$UA" "https://archive.org/download/$id/page/n${n}_w1400.jpg" -o "${label}_n${n}.jpg"
    echo "image ${label}_n${n}.jpg  <- https://archive.org/download/$id/page/n${n}_w1400.jpg"
  done
  curl -sL -A "$UA" "https://archive.org/download/$id/${id}_djvu.txt" -o "$id.txt"
  echo "---- OCR $label ($id)"
  awk '/ompleatur/{f=1} f{print; c++} c>=14{exit}' "$id.txt"
done <<< "$ITEMS"
# Motte 1729, vol. 1, printed p. 21 (Google scan on Wikimedia Commons, djvu page 65)
F="The_Mathematical_Principles_of_Natural_Philosophy_-_1729_-_Volume_1.djvu"
curl -sL -A "$UA" "https://thumb.wikimedia.org/wikipedia/commons/thumb/f/ff/$F/page65-1920px-$F.jpg" -o motte1729_p21.jpg
echo "image motte1729_p21.jpg  <- Commons File:$F page 65"
echo "---- Wikisource transcription, Page:$F/65"
curl -sL -A "$UA" "https://en.wikisource.org/w/index.php?title=Page:$F/65&action=raw" | grep -o "complete the parallelogram ''ABCD''"
