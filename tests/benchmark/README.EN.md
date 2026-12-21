# Benchmark toolkit: external reproduction and chimera positive controls

[中文文档](README.CN.md)

Purpose: support bias detection with EXTERNAL data. Nothing in this directory is
auto-downloaded — GB-level downloads and bioinformatics tools must be triggered
explicitly by the user.

## Scope

This directory provides the benchmark data contract, provenance gate, chimera
ground-truth validation, metric utilities, reverse-ablation tooling and contract
tests. It does not include an end-to-end scoring pipeline: `run_benchmark.py`
checks prerequisites and prints `NOT EXECUTED` for stages without configured
inputs, and `make_chimeras.py` validates ground truth rather than performing the
sequence swap itself.

## Contents

| Path | Role |
|---|---|
| `expected/accessions.yaml` | GTDB ar53 order-level template: 30 genomes (25 in-order + 5 out-group) plus the provenance block; selection rule under [Sources / licence / citation](#sources--licence--citation) |
| `expected/chimera_positives.yaml` | Planted-chimera ground truth template (position-known HGT positives) |
| `expected/taxonomy_mustpass.yaml` | Template for "must-pass" taxonomic relations |
| `fetch_datasets.sh` | Downloads the accession set from NCBI into `downloads/` (gitignored) |
| `make_chimeras.py` | Chimera ground-truth gate: validates `expected/chimera_positives.yaml` and `downloads/manifest.sha256`; sequence swapping is performed separately |
| `run_benchmark.py` | Preflight driver: probes external tools, the downloads manifest, the provenance record and ablation arguments; prints `NOT EXECUTED` for stages without configured inputs |
| `metrics.py` | precision / recall / F1 + block bootstrap CI (block = genome) |
| `provenance.py` | The `provenance:` block of [`expected/accessions.yaml`](expected/accessions.yaml): DOI / licence / retrieval date / checksum record; `run_benchmark` refuses when incomplete |
| `ablation.py` | Reverse ablation (step 4 of [How to run](#how-to-run-user-triggered)): compares two rankings that differ in exactly ONE factor, refuses otherwise |
| `perf_probe.py` | Performance-budget probe: times the pure-Python paths on synthetic data (60 markers x 60 taxa, seed `20260920`) against a 60 s ceiling; it reads no shipped data, calls no external tool, and leaves the "5% of total run time" denominator to the user's own log |
| `test_metrics_selfcheck.py` | pytest: metrics self-check including a must-fail control |
| `test_provenance_contract.py` | pytest: the [`provenance.py`](provenance.py) gate is two-sided (the shipped template must FAIL, a filled record must PASS) |
| `test_ablation_contract.py` | pytest: [`ablation.py`](ablation.py) refusal rules, tau controls and argument handling |

## How to run (user-triggered)

```bash
# 1. fetch genomes (GB-level; requires network + at least 5 GB of free disk — below that the script refuses and exits 2)
bash tests/benchmark/fetch_datasets.sh

# 2. validate the chimera ground-truth manifest
python tests/benchmark/make_chimeras.py --downloads tests/benchmark/downloads

# 3. benchmark preflight (requires mafft/trimal/FastTree/fasttree/astral on PATH; iqtree3 is NOT in this required list)
python tests/benchmark/run_benchmark.py --downloads tests/benchmark/downloads

# 4. reverse ablation — two completed runs, ONE declared factor change.
#    This stage needs no aligners: it reads two ranking TSVs and compares them.
python tests/benchmark/ablation.py \
    --run-a run_with_filter/Phase5_reports/markerfinder.marker_summary.tsv \
    --run-b run_without_filter/Phase5_reports/markerfinder.marker_summary.tsv \
    --score-column marker_quality_score \
    --factor hgt_filter=on:off --out-dir ablation_out
```

[`ablation.py`](ablation.py) rules: omitting `--factor` is refused (a ranking
difference with no named cause is not an ablation), and a second `--factor`
naming a different factor is refused because the difference would be
unattributable. Identical declared settings are refused because a factor with
no active change is not an ablation. Disagreement is reported as tie-corrected
Kendall tau-b plus per-marker rank displacement in `<prefix>.ablation.tsv`;
markers whose score is `NA` are excluded and named on stderr rather than ranked
as zero. `--score-column` defaults to `overall_score`, which is not a column in
`markerfinder.marker_summary.tsv`; pass `--score-column marker_quality_score`
for that product as shown above.

If any of mafft/trimal/FastTree/fasttree/astral is missing, `run_benchmark`
prints `NOT EXECUTED` per stage and exits non-zero; the benchmark never reports
a pass without its prerequisites.

## Sources / licence / citation

* Genomes: NCBI RefSeq accessions listed in `expected/accessions.yaml`
  (selection rule per [`expected/accessions.yaml`](expected/accessions.yaml): one GTDB ar53 order, 25 representative genomes
  within the order + 5 representatives from outside as out-group).
* Prerequisite: configure `expected/accessions.yaml` before fetching. Set
  `order` from `REPLACE_WITH_ORDER_NAME` to a concrete GTDB ar53 order, fill in
  the accessions and populate the five `provenance:` fields (`source_registry`,
  `doi`, `license`, `retrieved_utc`, `checksum_sha256`). Until then
  `fetch_datasets.sh` refuses to download and exits 2, and `run_benchmark`
  refuses to run on an incomplete provenance record. The end-to-end scoring
  stages are outside this toolkit (see Scope).
* Taxonomy truth: GTDB release r53 (Parks et al. 2021, doi:10.1038/s41587-021-00960-6).
* Downloaded data is NOT committed; `downloads/` is gitignored and
  `fetch_datasets.sh` records SHA-256 per file into `downloads/manifest.sha256`.
  The script calls `shasum -a 256` without a `sha256sum` fallback; `shasum` is
  provided with Perl, so where it is absent the script's `set -euo pipefail`
  aborts at the manifest step.