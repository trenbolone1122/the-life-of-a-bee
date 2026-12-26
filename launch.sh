#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-6} BEE_RENDER_THREADS=${BEE_RENDER_THREADS:-7}
export BEE_BUILD_THREADS=${BEE_BUILD_THREADS:-5} OMP_WAIT_POLICY=PASSIVE
export OPENBLAS_NUM_THREADS=1 SNOW_STATIC_CACHE=${SNOW_STATIC_CACHE:-1}
if [[ "$#" -gt 0 ]]; then exec "$@"; fi
