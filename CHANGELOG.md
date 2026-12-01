# Changelog

All notable changes to `q2-consensus-taxonomy` are documented in this file. The
project follows the QIIME 2 calendar versioning (`YYYY.MM.patch`).

## [Unreleased]

## [2026.12.1] — 2026-12-01

First public release. Tested with QIIME 2 2026.10 and QIIME 2 amplicon
2024.10.

### Actions
- `vote-consensus`: one consensus taxonomy from several classifications
  (e.g. SILVA, GTDB, Greengenes2), by lineage-consistent voting rank by
  rank. Each input votes with its classifier confidence
  (`--p-vote-weighting confidence`; `equal` gives one vote per input); the
  winner must be unique, reach `min_majority` and be supported by
  `min_votes` inputs.
- `summarize-consensus`: offline HTML report of assignment depth and
  consensus support, a `Resolution` summary and a searchable table with
  TSV export.

### Nomenclature
- Parses SILVA 128–138+, GTDB, Greengenes2 and Greengenes 13_8 strings and
  prefix-less lineages; placeholders (`uncultured`, `metagenome`, `sp.`,
  ...) count as unresolved.
- Relaxed matching (default) treats SILVA composite names and
  SILVA/GTDB/Greengenes2 cluster suffixes as compatible at every rank, and
  writes names without suffixes, so each feature is reported in one
  nomenclature. `--p-keep-suffixes` keeps shared suffixes.
- Built-in LPSN/GTDB synonym cross-walk, checked against LPSN with
  `scripts/check_synonyms_lpsn.py`, plus optional user synonyms.
- Output columns `Confidence` (weighted fraction of agreeing votes),
  `Resolution` and `Alternatives`.

### Distribution
- Installed from GitHub (`pip install --no-deps git+...`) or with the files
  in `environment-files/` (QIIME 2 Library format); `recipe/` builds a
  conda package from the release tag.
- CI: flake8 plus the test suite in the QIIME 2 2024.10 and 2026.10
  distributions, with coverage and a wheel-contents check.
