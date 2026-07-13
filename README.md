# SILAC Stable Isotope Labeling Spectrum Search Strategy

SILAC 双标谱图搜索与 P 重标效率拟合策略

This repository contains analysis utilities for a SILAC K/R labeling workflow
with proline C-13 relabeling. It is intended to accompany a manuscript as a
reference implementation for:

1. finding candidate heavy SILAC MS/MS spectra for light pFind
   peptide-spectrum matches (PSMs) under both full-proline and zero-proline
   relabeling hypotheses, and
2. estimating downstream proline relabeling efficiency from heavy precursor MS1
   isotope envelopes.

The code is designed for local processing of pFind output, centroided MGF
spectra, modification definitions, and pXtract/PFB binary spectra. The example
configuration files in this repository contain project-specific paths and
should be edited before running on another dataset.

## Workflow

```text
pFind PSM table + centroided MGF
        |
        v
main.py
        |
        v
SILAC_mix.csv
        |
        |--> python -m p_label_efficiency.ms2cos_stats
        |
        v
python -m p_label_efficiency.main
        |
        v
p_label_efficiency.csv
```

The upstream step filters light PSMs, searches nearby MS2 spectra in retention
time and neutral-mass space, and scores candidate heavy spectra with theoretical
heavy b/y ions. For each PSM, it evaluates two hypotheses:

- `fullP`: all proline residues carry the proline C-13 relabeling shift
- `zeroP`: no proline residue carries the proline C-13 relabeling shift

The downstream step reads `SILAC_mix.csv`, locates the corresponding light and
heavy precursor MS1 scans in PFB files, and enumerates the best proline
relabeling count `k`. The reported `p_efficiency` is `k_best / n_P`.

For implementation details, see:

- [docs/工作流说明_SILAC_P重标效率.md](docs/工作流说明_SILAC_P重标效率.md):
  complete Chinese workflow notes
- [重标筛选策略.md](重标筛选策略.md): upstream SILAC candidate search strategy
- [数值精度说明.md](数值精度说明.md): mass constants and numerical precision notes
- [p_label_efficiency/README.md](p_label_efficiency/README.md): downstream
  proline relabeling efficiency fitting

## Repository Layout

```text
.
├── main.py                    # upstream SILAC heavy MS2 candidate search
├── config.ini                 # upstream configuration template
├── spec_cache_util.py         # MGF loading and spectrum-window lookup
├── ion_util.py                # theoretical light/heavy b/y ions and SILAC shifts
├── ms2_match_util.py          # MS2 peak matching and cosine scoring
├── p_label_efficiency/        # downstream proline relabeling package
│   ├── main.py                # SILAC_mix.csv -> p_label_efficiency.csv
│   ├── fit.py                 # per-PSM k enumeration and efficiency fitting
│   ├── envelope.py            # MS1 isotope-envelope extraction
│   ├── pfb_reader.py          # PFB binary spectrum reader
│   ├── ms2cos_stats.py        # helper for choosing min_ms2_cos
│   └── tests/                 # unit and smoke tests
├── docs/                      # workflow and design notes
├── requirements.txt
└── Makefile
```

## Installation

Python 3.9 or newer is recommended.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

The test suite uses `pytest`. If it is not already available in your
environment, install it separately:

```bash
python3 -m pip install pytest
```

## Input Data

The full workflow expects the following files:

- pFind PSM table, configured by `[config] pfind_filered_path` in `config.ini`
- centroided MS2-only MGF files, configured by the `[raw]` section in
  `config.ini`
- pFind-style modification definition file, configured by
  `[config] modification_path`
- PFB files for downstream MS1 envelope fitting, configured by
  `p_label_efficiency/config.ini`

MGF titles are expected to contain a raw-file stem and scan identifier. The code
supports pFind-style titles such as:

```text
RAW_FILE_STEM.12345.12345.2.dta
```

and common `msconvert` MGF title formats.

Large raw data files are not included in this repository.

## Configuration

Before running the pipeline, edit the configuration files for your local paths:

- `config.ini`: upstream PSM table, MGF files, modification file, mass tolerance,
  retention-time tolerance, checkpoint path, and `SILAC_mix.csv` output path
- `p_label_efficiency/config.ini`: downstream `SILAC_mix.csv` input, PFB
  directory, isotope-envelope tolerance, process count, MS2-cosine filter, and
  `p_label_efficiency.csv` output path

The default downstream PFB filename pattern is:

```ini
[pfb]
filename_pattern = {raw}.pfb
```

Run commands from the repository root so that relative paths resolve as
expected.

## Usage

Run the upstream SILAC heavy MS2 candidate search:

```bash
make run
```

Equivalent direct command:

```bash
python3 main.py --configpath ./config.ini
```

The expected upstream output is:

```text
SILAC_mix.csv
```

Run downstream proline relabeling-efficiency fitting:

```bash
make plabel
```

Equivalent direct command:

```bash
python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini
```

Inspect the upstream MS2-cosine distribution before choosing a
`min_ms2_cos` threshold:

```bash
make ms2cos-stats
```

Equivalent direct command:

```bash
python3 -m p_label_efficiency.ms2cos_stats --configpath p_label_efficiency/config.ini
```

## Main Outputs

### `SILAC_mix.csv`

Produced by `main.py`. For each light PSM, this file reports candidate heavy
SILAC spectra under the full-proline and zero-proline hypotheses. Important
added fields include:

- `abundance`
- `light_match_len`
- `strategy`
- `fullP_n_candidates`
- `fullP_expected_heavy_mz`
- `fullP_ms2_cos`
- `fullP_heavy_match_len`
- `fullP_heavy_spec_id`
- `fullP_actual_heavy_mz`
- `fullP_mz_delta`
- `zeroP_n_candidates`
- `zeroP_expected_heavy_mz`
- `zeroP_ms2_cos`
- `zeroP_heavy_match_len`
- `zeroP_heavy_spec_id`
- `zeroP_actual_heavy_mz`
- `zeroP_mz_delta`

When a peptide has no proline residues, `strategy` is `shared`; the mathematically
equivalent zero-proline fields are left empty to avoid double counting.

### `p_label_efficiency.csv`

Produced by `p_label_efficiency.main`. This file appends downstream fitting
columns to `SILAC_mix.csv`, including:

- `light_ms1_scan`
- `heavy_ms1_scan`
- `heavy_source`
- `light_envelope`
- `n_P`
- `cosine_curve`
- `k_best`
- `p_efficiency`
- `skip_reason`

The command also writes a summary report next to the output file:

```text
p_label_efficiency.csv.summary.txt
```

## Tests

Run the downstream unit and smoke tests:

```bash
make test-plabel
```

Equivalent direct command:

```bash
python3 -m pytest p_label_efficiency/tests/ -v
```

The tests cover isotope-grid calculations, proline relabeling efficiency
fitting, skip reasons, configuration behavior, multiprocessing consistency, and
CLI smoke behavior.

## Reproducibility Notes

- The repository stores code and configuration templates, not the large raw MS
  data files.
- `config.ini` and `p_label_efficiency/config.ini` should be treated as editable
  templates for local datasets.
- `checkpoint.pkl`, `SILAC_mix.csv`, `p_label_efficiency.csv`,
  `p_label_efficiency.csv.summary.txt`, `*.cache`, and temporary MGF files are
  generated artifacts and are removed by `make clean`.
- The upstream implementation assumes K6/R10 SILAC heavy candidate discovery and
  evaluates proline relabeling with separate `fullP` and `zeroP` hypotheses.
- The downstream implementation reports a single best relabeling count `k_best`.
  For partially mixed proline-labeling populations, see the methodological
  limitation notes in [docs/工作流说明_SILAC_P重标效率.md](docs/工作流说明_SILAC_P重标效率.md).

## Citation

If you use this repository in a publication, please cite the accompanying
manuscript. Citation details will be added here after publication.

## License

No license file is currently included. Please contact the authors before
redistributing or reusing the code outside the intended manuscript-review
context.
