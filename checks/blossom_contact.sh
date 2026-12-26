#!/usr/bin/env bash
# Builds blossom_contact.cpp against this tree and runs it. CPU only; no CUDA or OptiX. Anything older than its source or ANY header is rebuilt,
# because objects built against different versions of legs.hpp link without complaint and give wrong feet.
#   checks/blossom_contact.sh flow 44.2 46.6 120 | clear 44.40 56 .1 | shaft 50.7 54.5 .2 | sip
#   NO_YIELD=1 is the control: florets ignore the legs and tongue, so clear and shaft must then report hits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; src="$(cd "$here/.." && pwd)"; out="${SCRATCH:-/dev/shm/bee_blossom}"; mkdir -p "$out"
cxx=(g++ -std=c++17 -O2 -march=native -fopenmp -g0 -w -I"$src/include")
exec 9>"$out/lock"; flock 9; objs=(); new=0
for f in src/legs src/shell src/optics src/wings src/blossom checks/blossom_contact ${TOOL:-}; do
  o="$out/$(basename "$f").o"; [[ $f = /* ]] && s="$f.cpp" || s="$src/$f.cpp"
  if [[ ! -e $o || $s -nt $o || -n $(find "$src/include" -name '*.hpp' -newer "$o" -print -quit) ]]; then "${cxx[@]}" -c "$s" -o "$o.tmp"; mv "$o.tmp" "$o"; new=1; fi
  objs+=("$o")
done
o="$out/sky.o"; if [[ ! -e $o || -n $(find "$src/include" -name '*.hpp' -newer "$o" -print -quit) ]]; then "${cxx[@]}" -x c++ -c - -o "$o" <<<'#include "blossom.hpp"
namespace bee{void skyGarden(Scene&,const Time&,V,float){}}'; new=1; fi
bin="$out/blossom_contact"; if [[ $new = 1 || ! -x $bin ]]; then g++ -fopenmp "${objs[@]}" "$o" -o "$bin.tmp"; mv "$bin.tmp" "$bin"; fi
flock -u 9; [[ $# -gt 0 ]] || exit 0; exec "$bin" "$@"
