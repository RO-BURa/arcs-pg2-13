#!/bin/sh
# usage: run_cases.sh BINARY ALLOWED t N m1 m2 ...  -- runs every case (case list from srcA/cases.py), 'oo' -> 13
BIN=$1; AL=$2; T=$3; N=$4; shift 4
python3 "$(dirname "$0")/../srcA/cases.py" 13 "$@" | while read i m rest; do
  ext=$(echo "$rest" | tr -d "()',"| sed 's/oo/13/')
  echo "case $i"; "$BIN" "$AL" $m $T $N $ext 2>&1
done
