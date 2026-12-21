# MarkerFinder

**Adaptive HGT-Aware Phylogenomic Pipeline for Prokaryotic Marker Gene Selection**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![PyPI](https://img.shields.io/pypi/v/markerfinder)](https://pypi.org/project/markerfinder/)
[![Python 3.10–3.14 (CI matrix)](https://img.shields.io/badge/python-3.10--3.14%20CI-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://img.shields.io/badge/tests-1027%20collected-brightgreen.svg)](#testing)
[![CI](https://github.com/ZengZichao/MarkerFinder/actions/workflows/ci.yml/badge.svg)](https://github.com/ZengZichao/MarkerFinder/actions/workflows/ci.yml)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)

[English README](README.EN.md) | [中文说明](README.CN.md) | [Manual (EN)](MANUAL.EN.md) | [Manual (CN)](MANUAL.CN.md)

MarkerFinder is a phylogenomic pipeline for prokaryotic marker gene selection
and species tree inference. It is designed around three common challenges:

1. **Rigid marker sets** — selects a dataset-adapted marker panel dynamically
2. **HGT contamination** — screens horizontal gene transfer phylogenetically and
   removes markers that would mislead species-tree inference
3. **MAG fragility** — applies quality-aware adaptive parameters to incomplete
   metagenome-assembled genomes

The primary documentation is in English; the main guides have parallel Chinese
translations. Operational pages listed as English-only below carry no language
suffix. See [CONTRIBUTING.md](CONTRIBUTING.md) for the documentation and test
conventions.

## Quick Start

```bash
# Option A: install from PyPI
pip install markerfinder

# Option B: source checkout with the recommended conda environment
git clone https://github.com/ZengZichao/MarkerFinder.git
cd MarkerFinder
conda env create -f environment.yml
conda activate markerfinder
pip install -e ".[dev]"

# Run (after preparing a GTDB-Tk marker directory)
markerfinder \
    -i genomes/ \
    -o output/ \
    -t 8 \
    --mode standard \
    --gtdb-markers-dir gtdbtk_out/align/marker_genes
```

External tools (HMMER, MAFFT, trimAl, IQ-TREE3, ASTRAL-III, FastTree2) must be on
`PATH`; see the manuals for HMM-mode setup, database preparation and full parameter
descriptions. The `gtdb_tk` marker mode reads the per-marker FASTA directory produced
by GTDB-Tk (`gtdbtk align`).

## Documentation

| Document | English | Chinese |
|---|---|---|
| Full README (features, parameters, outputs) | [README.EN.md](README.EN.md) | [README.CN.md](README.CN.md) |
| Manual (formats, schemas, troubleshooting) | [MANUAL.EN.md](MANUAL.EN.md) | [MANUAL.CN.md](MANUAL.CN.md) |
| Validation suite (data, cases, run record) | [validation/README.EN.md](validation/README.EN.md) | [validation/README.CN.md](validation/README.CN.md) |
| External benchmark and positive controls | [tests/benchmark/README.EN.md](tests/benchmark/README.EN.md) | [tests/benchmark/README.CN.md](tests/benchmark/README.CN.md) |
| Worked example (reproduction recipe) | [worked_example/README.md](worked_example/README.md) | — (English only) |
| Reference databases (what is fetched, not shipped) | [db/README.md](db/README.md) | — (English only) |
| Contributing guide | [CONTRIBUTING.md](CONTRIBUTING.md) | — (English only) |
| Security policy | [SECURITY.md](SECURITY.md) | — (English only) |
| Citation metadata | [CITATION.cff](CITATION.cff) | — |

## Conceptual Origin

MarkerFinder's integrative (concatenation + coalescence) marker-consistency
idea is methodologically derived from Steenwyk & King (2025), *Science* 390,
751–756, doi:10.1126/science.adw9456 — a paper retracted at the authors' own
request on 2026-02-05 (retraction notice: *Science* 391, 564,
doi:10.1126/science.aef5589). The retraction concerns the paper's biological
conclusion, not its methodological framework; MarkerFinder borrows only the
latter and implements, evaluates and defends it independently. See
[README.EN.md § Conceptual Origin](README.EN.md#conceptual-origin-with-retraction-note)
([中文](README.CN.md#概念来源含撤稿说明)) for the full citation and the
element-by-element mapping into this codebase.

## Testing

The repository has two test suites: the fast layer under `tests/` (unit,
integration and benchmark contracts) and the acceptance layer under
`validation/`. The fast layer runs in CI on every push and pull request; the
acceptance layer runs the real pipeline on real genomes and is exercised by a
separate nightly workflow.

| Suite / directory | What it covers | How to run |
|---|---|---|
| `tests/unit/`, `tests/integration/` | logic, parsing, schemas, wiring; external tools mocked | `pytest tests/unit tests/integration` |
| `tests/benchmark/` | benchmark contracts, metrics, provenance and ablation utilities (no GB download) | `pytest tests/benchmark` |
| `validation/` | full-feature, full-workflow runs on real genomes with measured detection metrics | `python validation/run_validation.py --all -n 8` |

`validation/capabilities.py` and `validation/cases/test_v90_capability_coverage.py`
make coverage checkable: every option, subcommand, exit code and output product
the software advertises is enumerated from the code, and any entry without a
case fails the suite. The matrix is regenerated by
`validation/run_validation.py` and uploaded as a CI artifact by
`validation-nightly.yml`.

## Authors

**Zengzichao (曾子超)** — [zengzichao@sjtu.edu.cn](mailto:zengzichao@sjtu.edu.cn) ·
[ORCID 0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)

**Yinzhao Wang** — [wyz@sjtu.edu.cn](mailto:wyz@sjtu.edu.cn) ·
[ORCID 0000-0001-8715-1386](https://orcid.org/0000-0001-8715-1386)

## Security and Citation

- Report security issues privately as described in [SECURITY.md](SECURITY.md).
- Citation metadata is maintained in [CITATION.cff](CITATION.cff); the full
  READMEs also provide a BibTeX entry.

## License

[MIT](LICENSE)