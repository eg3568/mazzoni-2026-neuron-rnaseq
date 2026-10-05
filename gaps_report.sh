#!/bin/bash
ROOT="/Users/eg3568/Library/CloudStorage/Dropbox-NYULangoneHealth/Ernesto Gonzalez Stivala/Home/Microscope pictures/BFP-expression"
OUT="$HOME/Desktop/neuron_quant/GAPS_REPORT.txt"
exec > "$OUT" 2>&1

echo "### 1. WHAT IS INSIDE THE AD FOLDER (any file type)"
ls -la "$ROOT/Day15-VAChT-Jun25/AD/" 2>&1
echo ""
echo "### 2. ALL FILE EXTENSIONS IN THE Day15-VAChT-Jun25 SESSION"
find "$ROOT/Day15-VAChT-Jun25" -type f | sed 's/.*\.//' | sort | uniq -c
echo ""
echo "### 3. ANY FILE ANYWHERE (not just nd2) MENTIONING AD / ASCL / DLX / iIN / GAD"
find "$ROOT" -type f \( -iname "*ASCL*" -o -iname "*DLX*" -o -iname "*iIN*" \
  -o -iname "AD-*" -o -iname "*_AD_*" -o -iname "*GAD*" \) \
  -not -path "*/Composites*" | sed "s#$ROOT/##" | head -60
echo ""
echo "### 4. FULL LISTING: Day 21 folder (which lines?)"
ls -1 "$ROOT/Neuronal markers/Day 21 - VAChT 4TF/" | head -50
echo ""
echo "### 5. FULL LISTING: Day 17 folders"
ls -1 "$ROOT/Neuronal markers/Day 17/NIL/" 2>&1
ls -1 "$ROOT/Neuronal markers/Day 17/NIL-8/" 2>&1
echo ""
echo "### 6. ARE THE TWO KOLF-Apr25 FOLDERS DUPLICATES?"
diff <(ls -1 "$ROOT/Day15-KOLF-Apr25/") <(ls -1 "$ROOT/Day15-KOLF-NGN2-Apr25/") \
  && echo "IDENTICAL FILE LISTS" || echo "(differences shown above)"
echo ""
echo "### 7. NEGATIVE CONTROL FILES (for threshold calibration)"
find "$ROOT" -name "*.nd2" -iname "*NEG*" -not -path "*/Discard/*" \
  | sed "s#$ROOT/##" | sort
echo "=================== END ==================="
