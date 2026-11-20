#!/bin/bash
# Build the aligned-spin BNS template bank (bank_raw.hdf) and 3-stage FIR hierarchies.
# Usage: bash scripts/make_bank.sh [--with-fast] [--force]
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "${ROOT_DIR}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE

NPROC="${NPROC:-$(nproc)}"
BUILD_FAST=0
FORCE=0

for arg in "$@"; do
    case "${arg}" in
        --with-fast|fast) BUILD_FAST=1 ;;
        --force) FORCE=1 ;;
        *) echo "Usage: $0 [--with-fast] [--force]" >&2; exit 1 ;;
    esac
done

O2_PSD="${ROOT_DIR}/data/H1L1-AVERAGE_PSD-1163174417-604800.txt"
O2_PSD_URL="https://raw.githubusercontent.com/gwastro/pycbc-config/master/O2/psd/H1L1-AVERAGE_PSD-1163174417-604800.txt.gz"
if [ ! -s "${O2_PSD}" ]; then
    mkdir -p "${ROOT_DIR}/data"
    curl -fSL "${O2_PSD_URL}" | gunzip -c > "${O2_PSD}.tmp"
    mv "${O2_PSD}.tmp" "${O2_PSD}"
fi

if [ ! -s "bank_raw.hdf" ] || [ "${FORCE}" = "1" ]; then
    pycbc_brute_bank \
        --verbose \
        --input-config "configs/bank.ini" \
        --output-file "bank_raw.hdf" \
        --minimal-match 0.97 \
        --tolerance 0.003 \
        --buffer-length 2 \
        --use-trimmed-buffer \
        --sample-rate 2048 \
        --low-frequency-cutoff 20.0 \
        --psd-file "${O2_PSD}" \
        --tau0-cutoff-frequency 20.0 \
        --tau0-start 59 \
        --tau0-end 276 \
        --tau0-crawl 500 \
        --tau0-threshold 0.5 \
        --placement-iterations 2000 \
        --nprocesses 1 \
        --seed 1
fi

if [ ! -s "bank_standard/bank.hdf" ] || [ "${FORCE}" = "1" ]; then
    mkdir -p "${ROOT_DIR}/bank_standard"
    pycbc_fir_bank \
        --fine-bank "${ROOT_DIR}/bank_raw.hdf" \
        --output-file "${ROOT_DIR}/bank_standard/bank.hdf" \
        --psd-file "${O2_PSD}" \
        --segment-length 512 \
        --sample-rate 2048 \
        --max-taps 501 6001 \
        --min-match 0.999 0.9999 \
        --n-processes "${NPROC}" \
        --force \
        --verbose
fi

if [ "${BUILD_FAST}" = "1" ] && { [ ! -s "bank_fast/bank.hdf" ] || [ "${FORCE}" = "1" ]; }; then
    mkdir -p "${ROOT_DIR}/bank_fast"
    pycbc_fir_bank \
        --fine-bank "${ROOT_DIR}/bank_raw.hdf" \
        --output-file "${ROOT_DIR}/bank_fast/bank.hdf" \
        --psd-file "${O2_PSD}" \
        --segment-length 512 \
        --sample-rate 2048 \
        --max-taps 401 6001 \
        --min-match 0.99 0.999 \
        --n-processes "${NPROC}" \
        --force \
        --verbose
fi
