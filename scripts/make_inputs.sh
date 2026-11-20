#!/bin/bash
# Generate the H1-L1 time/phase prior (statHL.hdf) and BNS injection set (injections.hdf).
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "${ROOT_DIR}"

export OMP_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE

pycbc_dtphase \
    --ifos H1 L1 \
    --relative-sensitivities 0.7 1.0 \
    --sample-size 5000000 \
    --snr-ratio 10.0 \
    --seed 10 \
    --smoothing-sigma 2 \
    --output-file "${ROOT_DIR}/statHL.hdf" \
    --verbose

pycbc_create_injections \
    --verbose \
    --config-files "${ROOT_DIR}/configs/injections.ini" \
    --gps-start-time 1186960000 \
    --gps-end-time 1187564800 \
    --time-step 100 \
    --time-window 40 \
    --seed 123407 \
    --output-file "${ROOT_DIR}/injections.hdf" \
    --force
