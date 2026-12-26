#!/usr/bin/env bash
# Render each numbered shot in a new process. Assemble only after all shots finish.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1 SNOW_STATIC_CACHE=1
export BEE_BUILD_THREADS=${BEE_BUILD_THREADS:-5} BEE_RENDER_THREADS=${BEE_RENDER_THREADS:-7}
export SNOW_SEGS=5 SNOW_DENOISE_FUR=1 BEE_OPEN=36
OUT=${OUT:-output/film}
mkdir -p "$OUT/frames" "$OUT/log" "$OUT/look"
NEG="$OUT/frames"
SOUND=${SOUND:-audio/out/bee_mix_v5.wav}
MASTER="$OUT/The-Life-of-a-Bee.mp4"
# All render settings are baked into the frame archive, not the MP4.
SAMPLES=(64 64 48 64 64 64 80 64 80 64 64 64 64)
name=(cell meal corridor takeoff turn meadow approach pollen nectar return sharing dusk dawn)
if [[ "${1:-}" == "assemble" ]]; then
  test -s "$SOUND"
  python3 -u production.py verify --dir "$NEG"
  python3 -u production.py encode --dir "$NEG" --master "$MASTER" --sound "$SOUND" --preset slow --crf 14
  python3 -u monitor.py "$MASTER" "$OUT/joins.jpg" --final
  python3 -u checks/pts.py "$MASTER"
  ffmpeg -nostdin -nostats -loglevel error -xerror -i "$MASTER" -map 0:v -map 0:a -f null -
  ffmpeg -nostdin -nostats -hide_banner -i "$MASTER" -vn -af ebur128=peak=true -f null - 2>&1 | tail -14
  sha256sum "$MASTER"
  exit
fi
test -x ./honey
sha256sum ./honey
for i in "$@"; do
  [[ "$i" =~ ^([0-9]|1[0-2])$ ]] || exit 2
  export BEE_SHUTTER=1 BEE_GLIDE=0
  export SNOW_CURVE=0
  # Trace actual cubic strands for the dense colony in the macro shots,
  # avoiding the acceleration-structure expansion of piecewise line segments.
  case "$i" in
    0|1|2|3|4|9|10|11|12) export SNOW_CURVE=1 ;;
  esac
  case "$i" in
    4|5|9) export BEE_SHUTTER=${FIELD_MOMENTS:-6} BEE_OPEN=36 BEE_GLIDE=${FLIGHT_GLIDE:-1} ;;
  esac
  log="$OUT/log/${name[$i]}.log"
  printf '%s shot %02d %-10s %s spp, glide %s, stepped moments %s\n' "$(date -u +%FT%TZ)" "$i" "${name[$i]}" "${SAMPLES[$i]}" "$BEE_GLIDE" "$BEE_SHUTTER"
  if ! bash launch.sh python3 -u production.py render --dir "$NEG" --shots "$i" --samples "${SAMPLES[@]}" >>"$log" 2>&1; then
    tail -12 "$log"
    exit 1
  fi
  tail -2 "$log"
  python3 -c "from production import MARKS; print(*MARKS[$i])" | xargs python3 monitor.py "$NEG" "$OUT/look/${name[$i]}.jpg" --width 384 --cols 3 --frames
  printf '%s %s %s\n' "$(date -u +%FT%TZ)" "$i" "${name[$i]}" >> "$OUT/log/completed"
done
