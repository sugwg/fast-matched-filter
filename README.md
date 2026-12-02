# Fast Matched Filter

Configuration files and scripts for the 1-week O2 binary neutron star search and
multi-core throughput benchmarks in *Thousandfold Faster Searches via Screened
Multiplicative Matched Filtering* (K. Kacanja and A. H. Nitz, 2026).

**[Interactive Figures (Three-Stage Factorization & Coarse-to-Fine Screening)](https://sugwg.github.io/fast-matched-filter/)**

## Setup

Python 3.11–3.13 with development headers (`Python.h`) is required.

```bash
python3 -m venv venv
source venv/bin/activate
pip install --upgrade pip setuptools wheel cython
pip install -r requirements.txt
```

`requirements.txt` installs the environment used in the paper, including
`PyCBC` ([gwastro/pycbc#5521](https://github.com/gwastro/pycbc/pull/5521)),
`matchedfilter` (`b37724b5`), and `lalsuite==7.26.16`.

## Data and Template Bank

Download the O2 GWOSC strain frames (GPS `1186960000`–`1187564800`) and build
the 171,828-template aligned-spin BNS bank and three-stage FIR hierarchies:

```bash
bash scripts/get_data.sh
bash scripts/make_bank.sh --with-fast
```

If a local O2 GWOSC archive is available, set `PYCBC_GWDATA_DIR` before running
`scripts/get_data.sh`.

## Throughput Benchmark

Run the multi-core steady-state benchmark on 10 O2 segments around GW170817
(4,160 s of valid H1+L1 strain):

```bash
python scripts/benchmark.py --cores 16
```

Pass `--preset conservative|fast|unscreened` to run a single configuration,
`--sweep` to scan $\rho_{\mathrm{th}} \in [5.0, 7.0]$, or `--output out.json`
to save results.

## One-Week O2 Search

Generate the H1–L1 time/phase prior (`statHL.hdf`) and BNS software injections
(`injections.hdf`), then plan and submit the PyCBC offline workflow (requires
Pegasus and HTCondor):

```bash
bash scripts/make_inputs.sh
bash scripts/run_search.sh --standard
```

Use `--fast` for the fast preset, `--baseline` for standard `pycbc_inspiral`,
and `--plan-only` to build the workflow without submitting.

## Repository Layout

- `configs/analysis.ini`: 1-week O2 hierarchical search (conservative preset)
- `configs/analysis_baseline.ini`: matching standard `pycbc_inspiral` search
- `configs/bank.ini`: aligned-spin BNS template bank prior
- `configs/injections.ini`, `configs/injections_workflow.ini`: BNS injection set
- `configs/executables.ini`, `configs/plotting.ini`: PyCBC workflow settings
- `scripts/`: data, bank, search, and benchmark scripts
- `docs/index.html`: standalone interactive figures (GitHub Pages)
- `requirements.txt`: pinned Python environment
