#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p results
docker run --rm --network=none --cpus=3 --mount "type=bind,src=$PWD,dst=/audit,readonly" \
 --mount "type=bind,src=$PWD/results,dst=/out" -w /audit \
 gcc@sha256:5e927c284bf55a7dc796262e311a0703344f62f41f5621eb56843111b1d37e15 python3 -u run.py /out
