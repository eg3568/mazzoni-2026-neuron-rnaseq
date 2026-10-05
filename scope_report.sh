#!/bin/bash
ROOT="/Users/eg3568/Library/CloudStorage/Dropbox-NYULangoneHealth/Ernesto Gonzalez Stivala/Home/Microscope pictures/BFP-expression"
OUT="$HOME/Desktop/neuron_quant/SCOPE_REPORT.txt"
exec > "$OUT" 2>&1

CANDIDATES=(
"Day15-VAChT-Jun25"
"Day 15_markers"
"More Day 15 markers"
"Neuronal markers"
"Day15-KOLF-Apr25"
"Day15-KOLF-May25"
"Day15-KOLF-NGN2-Apr25"
"Pool-Low-Med-Hi_Jul25"
"Before-After-Sorting"
"Lower vs Higher"
"Day 2 Higher ++ Isl1-2"
"Passaging-exp"
)

echo "SCOPE REPORT  $(date)"
echo "ROOT: $ROOT"
for c in "${CANDIDATES[@]}"; do
  echo ""
  echo "================================================================"
  echo "### $c"
  echo "================================================================"
  if [ ! -d "$ROOT/$c" ]; then echo "  (folder not found)"; continue; fi
  echo "-- counts per subfolder (Discard separated) --"
  find "$ROOT/$c" -name "*.nd2" -print0 \
    | xargs -0 -n1 dirname 2>/dev/null | sort | uniq -c \
    | sed "s#$ROOT/##"
  echo ""
  echo "-- filenames, Discard EXCLUDED (first 25) --"
  find "$ROOT/$c" -name "*.nd2" -not -path "*/Discard/*" -print0 \
    | xargs -0 -n1 basename 2>/dev/null | sort | head -25
  n=$(find "$ROOT/$c" -name "*.nd2" -not -path "*/Discard/*" | wc -l | tr -d ' ')
  d=$(find "$ROOT/$c" -name "*.nd2" -path "*/Discard/*" | wc -l | tr -d ' ')
  echo "  ... total kept = $n   in Discard = $d"
done

echo ""
echo "================================================================"
echo "### GRAND TOTAL across candidate folders (Discard excluded)"
echo "================================================================"
TOT=0
for c in "${CANDIDATES[@]}"; do
  n=$(find "$ROOT/$c" -name "*.nd2" -not -path "*/Discard/*" 2>/dev/null | wc -l | tr -d ' ')
  TOT=$((TOT+n))
done
echo "  $TOT files"

echo ""
echo "### ANY FOLDER ANYWHERE WHOSE NAME MENTIONS ASCL1 / DLX2 / AD / iIN"
find "$ROOT" -type d \( -iname "*ascl*" -o -iname "*dlx*" -o -iname "*AD*" -o -iname "*iIN*" \) \
  | sed "s#$ROOT/##"
echo ""
echo "### ANY .nd2 FILENAME MENTIONING GAD / ASCL / DLX / AD"
find "$ROOT" -name "*.nd2" \( -iname "*gad*" -o -iname "*ascl*" -o -iname "*dlx*" -o -iname "*AD-*" \) \
  -print0 | xargs -0 -n1 basename 2>/dev/null | sort -u | head -40
echo ""
echo "### ANY FOLDER MENTIONING DAY 19"
find "$ROOT" -type d -iname "*19*" | sed "s#$ROOT/##"
echo "=================== END ==================="
