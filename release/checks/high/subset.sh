#!/bin/sh
# Run from the proof bundle, one job at a time. Only selected inputs are recomputed.
set -eu
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
: "${PYTHON:=python3}"
for job in tie14/S99r tie14/independent_checks tie15/interface_constants tie15/independent_high tie15/independent_cubic tie16/frame_checks tie16/degree_checks tie16/S98zzzb-exact tie16/V188-exact tie16/V189-exact tie15/S98zzzq tie15/S98zzzs tie15/S98zzzu tie15/S98zzzw; do
    echo "# $job"
    (cd "replays/${job%/*}"; "$PYTHON" -B "${job##*/}.py")
    echo "# $job completed"
done
