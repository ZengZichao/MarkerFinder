# Contributing to MarkerFinder

Thank you for considering a contribution. This document describes the repository
layout, test layers, and documentation conventions so that a change fits the
project on the first try.

## Repository scope

This repository is the public software distribution: source code, tests, and
user-facing documentation for the released functionality. Keep manuscripts,
submission materials, peer-review documents, development plans, review findings,
and fix reports outside the repository. Documentation should describe the current
software interface and verified behavior, not internal process history.

## Test layers

The repository has two test suites. `tests/` is the fast layer, organized into
three directories; `validation/` is the acceptance layer.

| | `tests/` (fast layer) | `validation/` (acceptance layer) |
|---|---|---|
| Runs on | every push and pull request (`ci.yml`) | nightly schedule + manual dispatch (`validation-nightly.yml`) |
| Needs | pure Python; external tools mocked | real genomes (fetched from NCBI) and the external tools on `PATH` |
| Gate | the `ci-required` branch-protection check | never a pull-request gate |

- `tests/unit`, `tests/integration`, `tests/benchmark` — run in seconds:

  ```bash
  python -m pytest tests/unit -q
  python -m pytest tests/integration -q
  python -m pytest tests/benchmark -q
  ```

- `validation/` — 153 acceptance cases running the real pipeline end to end:

  ```bash
  python validation/run_validation.py --prepare   # first run: fetches 12 RefSeq proteomes and builds fixtures
  python validation/run_validation.py -n 4        # everything except the slow planted-chimera case
  ```

## Local setup

```bash
conda env create -f environment.yml
conda activate markerfinder
pip install -e ".[dev]"
python -m markerfinder --check
```

The acceptance layer additionally needs `hmmsearch`, `mafft`, `trimal`,
`FastTree`, `astral` and (for the v09 support-scale case) `iqtree3` on
`PATH`. `environment.yml` installs that set, and more than that set: it also
carries `checkm-genome` (the pipeline's optional Phase 0 quality tool) and
`ncbi-datasets-cli`, which the pipeline never calls but which
`python validation/run_validation.py --prepare` needs — `01_fetch_genomes.py`
resolves the fixture lineages through the `datasets` CLI. So `environment.yml`
is a superset of the tool surface in
`markerfinder/utils/dependency_check.py` (`EXTERNAL_TOOLS`), not an exact match.

### The third-party HMM library

The TIGRFAM/Pfam profiles behind `--marker-mode hmm` are **not redistributed**
(see `db/README.md`). On a fresh checkout the hmm-mode validation cases
report themselves as **skipped** rather than failed. To run them for real:

```bash
python3 scripts/fetch_marker_db.py --auto      # assembles db/gtdb_markers from a GTDB-Tk install
python validation/scripts/02_build_marker_sets.py   # builds validation/data/hmms/ and the marker fixtures
```

## Conventions a pull request is held to

1. **Bilingual documentation.** Every bilingual document ships as an `*.EN.md` /
   `*.CN.md` pair, with English as the primary text. Pages without a language
   suffix are English-only operational pages listed in `README.md`. Update both
   halves of a pair together. The repository checks pairing, parallel heading
   shape, shared measured numbers, CLI flags, glossary rows, and README badge
   counts:

   ```bash
   python -m pytest \
     tests/unit/test_docs_are_bilingual.py \
     tests/unit/test_docs_numbers_are_current.py \
     tests/unit/test_manual_glossary_is_complete.py -q
   ```

2. **Accurate numbers.** Suite counts are stated in the READMEs only and are
   re-measured from the tree on every run
   (`tests/unit/test_docs_numbers_are_current.py`); a stale figure fails a test.
   If your change alters a measured quantity, re-run the relevant validation
   cases before merging.

3. **Current, user-facing documentation.** Document behavior that is implemented
   and supported in the current code. Do not add changelog narration, internal
   review findings, fix reports, development plans, or manuscript material to
   public documentation.

4. **Skips must say why.** A case that cannot be measured in a given
   environment (missing optional binary, unfetched third-party library)
   calls `pytest.skip` with the reason and the command that would make it
   measurable. A bare failure is reserved for a real regression.

5. **Declare what you cover.** Acceptance cases declare the capability they
   exercise with `@pytest.mark.capability(...)`; the coverage matrix is built
   from those declarations, so an undeclared case is invisible to it.

## Commit and pull-request style

- Titles follow the existing pattern: `type(scope): summary`
  (`fix(validation): …`, `feat(cli): …`, `docs: …`).
- One logical change per pull request; the fast CI runs the whole matrix on
  CPython 3.10–3.14, so unrelated churn only widens the review surface.

## Reporting bugs and security issues

Use the issue templates. Security-relevant reports go through the private
channel described in `SECURITY.md` — never a public issue.