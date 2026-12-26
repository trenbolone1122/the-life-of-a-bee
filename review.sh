#!/usr/bin/env bash
# Render the complete film at a sparse shutter cadence, using a fresh process
# at every cut so no set from a previous shot competes for host memory.
set -euo pipefail
cd "$(dirname "$0")"
OUT=${OUT:-output/review}
SOUND=${SOUND:-audio/out/bee_mix_v5.wav}
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE SNOW_STATIC_CACHE=1 SNOW_CURVE=1 BEE_GLIDE=1
mkdir -p "$OUT/frames" "$OUT/log"
for i in "$@"; do
  [[ "$i" =~ ^([0-9]|1[0-2])$ ]] || exit 2
  echo "$(date -u +%T) camera $i"
  args=$(python3 -c "from production import EDGES;print(*range(EDGES[$i],EDGES[$i+1],12))")
  bash launch.sh python3 -u production.py select --width 640 --spp 8 --dir "$OUT/frames" --frames $args >"$OUT/log/$i" 2>&1 || { tail -8 "$OUT/log/$i"; exit 1; }
  tail -2 "$OUT/log/$i"
done
if [[ "$(find "$OUT/frames" -maxdepth 1 -name 'f_*.ppm'|wc -l)" -eq 390 ]]; then
  bash launch.sh python3 -u production.py animatic --width 640 --spp 8 --fps 5 --dir "$OUT/frames" --sound "$SOUND" --master "$OUT/cut.mp4"
  python3 monitor.py "$OUT/cut.mp4" "$OUT/cut.jpg"
fi
