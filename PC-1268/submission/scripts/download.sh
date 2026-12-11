#!/bin/sh
# Download raw public data for PC-1268. Usage: sh scripts/download.sh <datadir>
set -e
D=${1:-data/raw}
mkdir -p "$D/eop" "$D/esmgfz"
# IERS EOP 20 C04 from the IERS EOP Product Center (Paris Observatory), updated daily
curl -sS -f -m 300 -o "$D/eop/eopc04.1962-now" https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now
B=https://rz-vm480.gfz.de/files/ESMGFZ/EAM
for c in AAM OAM HAM SLAM; do
  mkdir -p "$D/esmgfz/$c"
  curl -sS -f -m 120 "$B/operational_$c/" | grep -o "ESMGFZ_${c}_v[0-9.]*_[0-9]*h_[0-9]\{4\}\.asc" | sort -u > "$D/esmgfz/$c/files.txt"
  for f in $(cat "$D/esmgfz/$c/files.txt"); do
    case "$f" in ESMGFZ_SLAM_v1.1_*) continue;; esac   # superseded SLAM v1.1 (v1.2 used)
    [ -s "$D/esmgfz/$c/$f" ] || curl -sS -f -m 300 -o "$D/esmgfz/$c/$f" "$B/operational_$c/$f"
  done
done
