#!/usr/bin/env bash
# Selected proof frames for flight, takeoff and dusk.
set -euo pipefail
cd "$(dirname "$0")/.."
export SNOW_CURVE=1 BEE_GLIDE=1 BEE_CHECK=1 BEE_SHUTTER=1
export OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1
OUT=${OUT:-output/pickups}
mkdir -p "$OUT"
group(){
 local set="$1"
 shift
 local selection
 selection="$(IFS=,;echo "$*")"
 bash launch.sh ./honey 1280 720 36 "$OUT" "$selection"
 python3 monitor.py "$OUT" "$OUT/$set.jpg" --frames "$@" --width 394 --cols 3 --jpg "$OUT/stills"
}
group push 1200 1260 1271 1284 1296 1305 1320 1332 1405
group flight 1506 1580 1596 1810 2097 3396 3717 3756 3790 3825 3839
group rest 4150 4190 4278 4290 4415 4434
touch "$OUT/done"
