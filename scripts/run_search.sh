#!/bin/bash
# Plan (and optionally submit) the 1-week O2 H1+L1 PyCBC offline workflow.
# Usage: bash scripts/run_search.sh [--standard|--fast|--baseline] [--plan-only]
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "${ROOT_DIR}"

MODE="standard"
PLAN_ONLY=0

for arg in "$@"; do
    case "${arg}" in
        --standard|standard) MODE="standard" ;;
        --fast|fast) MODE="fast" ;;
        --baseline|baseline) MODE="baseline" ;;
        --plan-only) PLAN_ONLY=1 ;;
        *) echo "Usage: $0 [--standard|--fast|--baseline] [--plan-only]" >&2; exit 1 ;;
    esac
done

GWOSC_URL="${PYCBC_GWOSC_URL:-https://gwosc.org}"
OUTPUT_DIR="${ROOT_DIR}/output_${MODE}"
HTML_DIR="${ROOT_DIR}/html_${MODE}"

CONFIG_OVERRIDES=(
    "results_page:output-path:${HTML_DIR}"
    "workflow-segments:segments-database-url:${GWOSC_URL}"
)

if [ "${MODE}" = "baseline" ]; then
    CONFIG_FILES=(
        "${ROOT_DIR}/configs/analysis_baseline.ini"
        "${ROOT_DIR}/configs/plotting.ini"
        "${ROOT_DIR}/configs/executables.ini"
        "${ROOT_DIR}/configs/injections_workflow.ini"
    )
    CONFIG_OVERRIDES+=(
        "executables:inspiral:$(command -v pycbc_inspiral)"
        "pegasus_profile-inspiral:condor|request_cpus:4"
        "single_template:high-frequency-cutoff:800"
        "plot_range:high-frequency-cutoff:800"
        "plot_spectrum:high-frequency-cutoff:800"
    )
else
    CONFIG_FILES=(
        "${ROOT_DIR}/configs/analysis.ini"
        "${ROOT_DIR}/configs/plotting.ini"
        "${ROOT_DIR}/configs/executables.ini"
        "${ROOT_DIR}/configs/injections_workflow.ini"
    )
    if [ "${MODE}" = "fast" ]; then
        CONFIG_OVERRIDES+=(
            "workflow-tmpltbank:tmpltbank-pregenerated-bank:${ROOT_DIR}/bank_fast/bank.hdf"
            "workflow-splittable:tmpltbank-directory:../bank_fast"
            "inspiral:snr-threshold:6.5"
            "inspiral:ratio-filter-false-dismissal:0.01"
            "inspiral:followup-num-bins:100"
            "inspiral:followup-keep-loudest:20"
            "coinc-full_data:timeslide-interval:0.025"
            "fit_by_template:stat-threshold:6.7"
            "sngls:trigger-cuts:newsnr_sgveto_psdvar:6.5:lower"
            "results_page:analysis-subtitle:\"1-Week O2 H1+L1 BNS Search around GW170817 (Fast Preset)\""
        )
    fi
fi

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE

pycbc_make_offline_search_workflow \
    --workflow-name "bns_${MODE}" \
    --output-dir "${OUTPUT_DIR}" \
    --config-files "${CONFIG_FILES[@]}" \
    --config-overrides "${CONFIG_OVERRIDES[@]}" \
    --plan-now

if [ "${PLAN_ONLY}" = "0" ]; then
    (cd "${OUTPUT_DIR}" && ./start)
fi
