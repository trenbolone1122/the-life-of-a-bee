#!/usr/bin/env bash
# Builds and runs probe_contact.cpp against any copy of the film. CPU only; no CUDA, OptiX or meadow.
#   checks/probe_contact.sh SOURCE_DIR land 42 45.4 60 out.csv
#   SCRATCH (default /dev/shm/bee_probe) holds about 2 MB of objects per source tree.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; src="$(cd "${1:-$here/..}" && pwd)"; shift || true
out="${SCRATCH:-/dev/shm/bee_probe}/$(basename "$src")"; mkdir -p "$out"
cxx=(g++ -std=c++17 -O2 -march=native -fopenmp -g0 -w -ffunction-sections -fdata-sections -I"$src/include")
for p in legs shell optics blossom field; do
  if [[ ! -e $out/$p.o || $src/src/$p.cpp -nt $out/$p.o || -n $(find "$src/include" -name '*.hpp' -newer "$out/$p.o" -print -quit) ]]; then "${cxx[@]}" -c "$src/src/$p.cpp" -o "$out/$p.o"; fi
done
# The mangled names are read from the objects, so a changed signature is noticed here and not silently skipped.
wrap=(); def=()
for f in legs legsOn legsOver shell optics daisy; do
  case $f in legs*) o=legs;; daisy) o=blossom;; *) o=$f;; esac
  sym=$(paste <(nm --defined-only "$out/$o.o" | awk '$2=="T"{print $3}') <(nm -C --defined-only "$out/$o.o" | awk '$2=="T"{sub(/^[^ ]+ T /,"");print}') | awk -F'\t' -v f="bee::$f(" 'index($2,f)==1{print $1}')
  [[ $f != legsOver || -n $sym ]] || continue                # older trees do not have it
  [[ $(wc -w <<<"$sym") == 1 ]] || { echo "cannot find bee::$f in $o.o" >&2; exit 2; }
  wrap+=("-Wl,--wrap=$sym"); def+=("-DSYM_$f=\"$sym\"")
done
if [[ ! -e $out/probe || -n $(find "$here/probe_contact.cpp" "$out"/*.o -newer "$out/probe" -print -quit) ]]; then
  "${cxx[@]}" "${def[@]}" "$here/probe_contact.cpp" "$out"/{legs,shell,optics,blossom,field}.o "${wrap[@]}" -Wl,--gc-sections -s -o "$out/probe"
fi
[[ $# == 0 ]] || exec "$out/probe" "$@"
