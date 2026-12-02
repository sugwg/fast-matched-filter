# Thousandfold Faster Searches via Screened Multiplicative Matched Filtering

**Keisi Kacanja and Alexander H. Nitz** (Syracuse University, 2026)

[![arXiv](https://img.shields.io/badge/arXiv-2612.00650-b31b1b.svg)](https://arxiv.org/abs/2612.00650)
[![PDF](https://img.shields.io/badge/PDF-arXiv:2612.00650-blue.svg)](https://arxiv.org/pdf/2612.00650)
[![INSPIRE-HEP](https://img.shields.io/badge/INSPIRE--HEP-Kacanja:2026buc-001628.svg)](https://inspirehep.net/literature/3236284)
[![Interactive Figures](https://img.shields.io/badge/Interactive_Figures-GitHub_Pages-0d9488.svg)](https://sugwg.github.io/fast-matched-filter/)

**[Paper on arXiv (2612.00650)](https://arxiv.org/abs/2612.00650)** · **[Interactive Figures (Three-Stage Factorization & Coarse-to-Fine Screening)](https://sugwg.github.io/fast-matched-filter/)**

## Abstract

> Matched filtering is the standard method for detecting weak phase-coherent signals in noisy data in gravitational-wave astronomy. Standard Fourier-domain implementations correlate multi-hundred-second data segments that far exceed processor cache capacities, leading to algorithms that are bottlenecked by memory bandwidth. We introduce a hierarchical matched-filtering method that factors each waveform of a template bank into three filter components. The first two components factor out the common phase evolution of large nested groups of templates, while the third component contains the remaining unique portion of each template. Because the first two components are shared between many templates, the computational cost is dominated by applying this final filter. Each final filter is small enough ($< 0.25\,\mathrm{s}$) to stay in processor cache. These short filters allow us to process the data in $1\,\mathrm{s}$ blocks. Because nearly all blocks contain no signal and the global search threshold corresponds to a rare excursion in any individual block, a quick screening check rules out $> 98\%$ of blocks without evaluating the full-resolution filter. Our approach accelerates matched filtering by $770$–$2{,}200\times$ while matching or exceeding standard search sensitivity. This reduces a one-year, two-detector binary neutron star search to hours on a desktop workstation and makes $10^7$–$10^9$-template searches for subsolar-mass, eccentric, spin-precessing, and next-generation observatory signals practical on existing clusters. The method also applies to similarly structured problems that demand high sensitivity and use large-bank searches with a shift-invariant coordinate and smooth relative phase evolution across nearby templates.

<p align="center">
  <img src="docs/power_throughput.png" alt="Algorithmic efficiency and hardware compute per 100 W across full-sensitivity 20 Hz BNS matched-filter pipelines" width="100%" />
</p>

**Supplemental Fig. S1:** Algorithmic efficiency (bottom axis) and operation cost per analyzed second $\dot{F}$ (top axis) versus achieved hardware compute per $100\,\mathrm{W}$ of processor power across full-sensitivity $20\,\mathrm{Hz}$ BNS matched-filter pipelines. Dashed diagonals indicate constant wall-clock search speed ($\times\,\text{real-time}$ per $100\,\mathrm{W}$). Moving from $512\,\mathrm{s}$ FFTs to cache-resident $1\,\mathrm{s}$ Stage-3 blocks and coarse-to-fine frequency screening shifts both upward and rightward by orders of magnitude.

---

## Citation

From [INSPIRE-HEP](https://inspirehep.net/literature/3236284):

```bibtex
@article{Kacanja:2026buc,
    author = "Kacanja, Keisi and Nitz, Alexander H.",
    title = "{Thousandfold Faster Searches via Screened Multiplicative Matched Filtering}",
    eprint = "2612.00650",
    archivePrefix = "arXiv",
    primaryClass = "astro-ph.IM",
    month = "12",
    year = "2026"
}
```

---

## Setup

Configuration files and scripts for the 1-week O2 binary neutron star search and
multi-core throughput benchmarks. Python 3.11–3.13 with development headers
(`Python.h`) is required.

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
- `docs/power_throughput.png`: Supplemental Fig. S1 pipeline efficiency & power roofline
- `requirements.txt`: pinned Python environment
