#!/bin/sh
set -eu
cd "$(dirname "$0")"
dest="${1:-results}"
if [ "$#" -gt 0 ]; then shift; fi
mkdir -p "$dest"
if [ -e ../../../src/T208.cpp ]; then base=../../..; entry=release/checks/additional
else base=../..; entry=checks/additional; fi
exec "${DOCKER:-docker}" run --network=none --cpus=1 --rm --pull=never \
  --mount "type=bind,src=$(cd "$base" && pwd),dst=/bundle,readonly" \
  --mount "type=bind,src=$(cd "$dest" && pwd),dst=/out" \
  --tmpfs /scratch:exec,mode=1777,size=96m -e CHECK_SCRATCH=/scratch -e TMPDIR=/scratch -w "/bundle/$entry" \
  gcc@sha256:5e927c284bf55a7dc796262e311a0703344f62f41f5621eb56843111b1d37e15 \
  python3 -Bu run.py /out "$@"
