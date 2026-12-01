# `q2-consensus-taxonomy`

**Multi-database consensus taxonomy with LCA resolution and LPSN/GTDB nomenclature harmonization — a QIIME 2 plugin**

[![CI](https://github.com/LaBiOmicS/q2-consensus-taxonomy/actions/workflows/ci.yml/badge.svg)](https://github.com/LaBiOmicS/q2-consensus-taxonomy/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/LICENSE)
[![QIIME 2](https://img.shields.io/badge/QIIME%202-2024.10%20%7C%202026.10-purple.svg)](https://qiime2.org)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org)

**Website:** <https://labiomics.github.io/q2-consensus-taxonomy/>

QIIME 2 plugin that combines taxonomy assignments obtained against several
reference databases (SILVA, Greengenes2, GTDB, HOMD, GSR-DB, ...) into one
consensus `FeatureData[Taxonomy]`.

Developed by **LaBiOmicS** — Laboratory of Bioinformatics and Omics Sciences, University of Mogi das Cruzes.

## 1. Installation

`q2-consensus-taxonomy` is tested in CI against **QIIME 2 2026.10** and the
**QIIME 2 amplicon 2024.10** distribution. Since 2026.4 the amplicon
plugins ship in the main QIIME 2 distribution.

```bash
# QIIME 2 2026.10
wget https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.10/qiime2/released/rachis-qiime2-linux-64-conda.yml
conda env create -n qiime2-2026.10 --file rachis-qiime2-linux-64-conda.yml
conda activate qiime2-2026.10
pip install --no-deps git+https://github.com/LaBiOmicS/q2-consensus-taxonomy.git
qiime dev refresh-cache
q2-consensus-taxonomy-check
```

For QIIME 2 amplicon 2024.10, use
`https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml`
as the environment file. Every runtime dependency of the plugin is part of
both distributions, hence `--no-deps`. Ready-made environment files that
include the plugin are in [environment-files/](https://github.com/LaBiOmicS/q2-consensus-taxonomy/tree/main/environment-files/).

For development:

```bash
git clone https://github.com/LaBiOmicS/q2-consensus-taxonomy.git
cd q2-consensus-taxonomy
conda env update -n qiime2-2026.10 --file environment.yml   # pytest, pytest-cov, flake8
pip install -e . --no-deps
pytest && flake8
```

## 2. How the consensus is built

1. **Parsing and harmonization.** Each taxonomy string becomes a 7-rank
   lineage (Domain → Species). Supported formats: SILVA 138+/GTDB/GG2
   (`d__`), Greengenes 13_8 (`k__`, epithet-only species), SILVA 128/132
   (`D_0__`…`D_6__`) and prefix-less lineages. Placeholders such as
   `uncultured`, `metagenome`, `unidentified`, `Ambiguous_taxa` or `sp.` are
   treated as unresolved. Names are harmonized with a built-in LPSN/GTDB
   synonym cross-walk (e.g. *Firmicutes* → *Bacillota*,
   *Propionibacterium acnes* → *Cutibacterium acnes*, with the genus
   updated accordingly) plus optional user synonyms.
2. **Lineage-consistent, confidence-weighted voting.** Votes are counted
   rank by rank. By default each input votes with the classifier
   confidence of its assignment (`--p-vote-weighting confidence`), so a
   weak call (e.g. a species on a region that cannot separate species)
   counts less than a strong one; this adapts to any region, platform or
   habitat without configuration. The winner must be unique (ties never
   win), reach `min_majority` of the weight cast at that rank and be
   supported by `min_votes` inputs. A taxonomy that disagrees with the
   consensus at a higher rank counts as dissent at all lower ranks, so the
   result is always a single, coherent lineage.
3. **Naming conventions (`--p-genus-matching relaxed`, default).**
   SILVA, GTDB and Greengenes2 name the same taxa differently, at every
   rank. In relaxed mode SILVA composite taxa are compatible with their
   members (`g__Escherichia-Shigella` ~ `g__Escherichia`,
   `o__Peptostreptococcales-Tissierellales` ~ `o__Tissierellales`), and
   SILVA/GTDB/Greengenes2 cluster suffixes are ignored at all ranks
   (`g__Prevotella_9` ~ `g__Prevotella_A` ~ `g__Prevotella`,
   `p__Bacillota_A` ~ `p__Bacillota`, `c__Clostridia_258483` ~
   `c__Clostridia`, `g__Blautia_A_141781` ~ `g__Blautia`), also inside
   species names. Without this, a Clostridia ASV on which all databases
   agree down to species would be truncated at Domain because SILVA says
   `p__Firmicutes` and GTDB `p__Bacillota_A`. Synonyms also apply to
   suffixed names (`p__Firmicutes_A` -> `p__Bacillota_A`). The most
   specific compatible taxon wins; a composite is reported only when no
   member has a majority. Names are written **without suffixes** by
   default, so every feature is reported in one nomenclature whatever
   databases supported it (otherwise one Clostridia ASV could come out as
   `p__Bacillota` and another as `p__Bacillota_A`). With
   `--p-keep-suffixes` (only sensible when all inputs follow GTDB) the
   suffix shared by the supporting inputs is kept (`g__Blautia_A` +
   `g__Blautia_A_141781` -> `g__Blautia_A`). Distinct GTDB phyla such as
   `Bacillota` and `Bacillota_A` share a key at phylum rank but still
   conflict at class (*Bacilli* vs *Clostridia*). Ties still never win.
4. **LCA truncation.** The lineage stops at the first rank without
   consensus.
5. **Output columns.** The output is a regular `FeatureData[Taxonomy]`
   (tools that read only `Taxon` are unaffected) with two extra columns:

   | Column | Meaning |
   | :--- | :--- |
   | `Confidence` | Weighted fraction of agreeing votes at the weakest supported rank (`0.0` for `Unassigned`). It measures agreement between inputs, not the probability that the call is correct. |
   | `Resolution` | Deepest consensus rank (`Species`, `Genus`, ...); `<Rank>-group` when several candidates remain at the next rank (`Species-group`: one of the listed species); `Unassigned`. |
   | `Alternatives` | Candidate taxa at the rank where resolution stopped, or minority species of a complete lineage, with their weighted support, e.g. `s__Streptococcus mitis [0.50] \| s__Streptococcus oralis [0.50]`. |

   Disagreement between databases is therefore reported as ambiguity
   instead of being silently truncated.

## 3. Usage

```bash
qiime consensus-taxonomy vote-consensus \
  --i-taxonomies taxonomy_silva.qza taxonomy_gg2.qza taxonomy_gtdb.qza \
  --p-min-majority 0.5 \
  --p-min-confidence 0.7 \
  --p-unclassified-handling ignore_missing \
  --p-min-votes 2 \
  --p-species-delimiter space \
  --p-n-jobs 4 \
  --o-consensus-taxonomy taxonomy_consensus.qza

qiime consensus-taxonomy summarize-consensus \
  --i-taxonomy taxonomy_consensus.qza \
  --o-visualization taxonomy_consensus.qzv
```

## 4. Parameters

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--i-taxonomies` | required | Taxonomies of the same features from different databases/classifiers. |
| `--p-min-majority` | `0.5` | Fraction (0.5–1.0) of the votes at a rank the winner must reach. With 3 databases, `0.5` accepts 2-of-3; use `0.67`+ to require stronger agreement. |
| `--p-min-confidence` | `0.0` | Input assignments with classifier confidence below this value are treated as unclassified. Missing/negative confidences (`-1`) are accepted. |
| `--p-unclassified-handling` | `ignore_missing` | `ignore_missing`: unresolved ranks and features absent from a table abstain. `strict`: they vote "unclassified" against resolved taxa. |
| `--p-min-votes` | `1` | Minimum number of input taxonomies supporting the winner at each rank. With `ignore_missing`, use `2` so that a single database cannot decide ranks the others leave unresolved. |
| `--m-synonyms-file` | none | Extra synonyms as QIIME 2 metadata (recorded in provenance; **preferred**). IDs are the names to replace, column `accepted_name` holds the accepted name. Rank prefixes are required and both names must be of the same rank. |
| `--p-synonyms-file` | none | Same as above as a JSON object `{"old": "accepted"}` or TSV `old<TAB>accepted`. Only the path is recorded in provenance, not the content. |
| `--p-vote-weighting` | `confidence` | `confidence`: each input votes with its classifier confidence for that feature (missing, negative or > 1 values weigh 1). `equal`: one vote per input. |
| `--p-keep-suffixes` | `False` | Relaxed matching only: keep the cluster suffix shared by the supporting inputs (`g__Blautia_A`). Default writes suffix-free names so all features share one nomenclature. |
| `--p-genus-matching` | `relaxed` | `relaxed`: SILVA composite taxa and SILVA/GTDB/Greengenes2 cluster suffixes are matched at every rank (see above). `exact`: names must be identical at every rank. |
| `--p-use-builtin-synonyms` | `True` | Apply the built-in LPSN/GTDB cross-walk. |
| `--p-use-silva-group-synonyms` | `False` | Map SILVA bracketed groups to the current genus of their type species (table below). Opt-in because a SILVA group may contain other species. |
| `--p-species-delimiter` | `space` | `space` (`s__Cutibacterium acnes`) or `underscore` (`s__Cutibacterium_acnes`). GTDB suffixes are preserved (`s__Streptococcus_A mitis`). |
| `--p-n-jobs` | `1` | Worker processes (`0` = all CPUs). Used for ≥ 5000 features. |

## 5. Synonym dictionary

The built-in cross-walk (`q2_consensus_taxonomy/lpsn_synonyms.json`, 79
entries) is deliberately conservative:

- Genera that were only partially split (e.g. *Lactobacillus*,
  *Propionibacterium*) are **not** renamed at genus level; only the
  transferred species are.
- Only renames of the *same* taxon are applied. Heterotypic mergers that
  change a taxon's circumscription are not: for example, LPSN currently
  places *Campylobacterota* in *Pseudomonadota*, but GTDB-based databases
  keep it as a separate phylum, so *Epsilonbacteraeota* is only harmonized
  to *Campylobacterota*.

Every entry was last checked against LPSN on 2026-11-17 (0 discrepancies
apart from the two documented exceptions). Re-run the check before a
release:

```bash
python scripts/check_synonyms_lpsn.py   # exit status 1 if any entry is flagged
```

Add your own entries with `--m-synonyms-file`, e.g. `synonyms.tsv`:

```
id	accepted_name
g__Escherichia-Shigella	g__Escherichia
```

### 5.1 SILVA genus groups

| SILVA name | Handling |
| :--- | :--- |
| Composite genera (`Escherichia-Shigella`, `Burkholderia-Caballeronia-Paraburkholderia`, ...) | Automatic (relaxed matching). |
| Numbered / *sensu stricto* clusters (`Prevotella_9`, `Clostridium_sensu_stricto_1`), GTDB suffixes (`Prevotella_A`, `Bacillota_A`) and Greengenes2 IDs (`Blautia_A_141781`) | Automatic at every rank (relaxed matching). |
| Bracketed groups with a species-level assignment (`s__[Ruminococcus]_gnavus`) | Automatic: the species is transferred (*Mediterraneibacter gnavus*) and its genus follows. |
| Bracketed groups assigned only at genus level | Opt-in `--p-use-silva-group-synonyms`, for the 5 groups whose type species was moved to a validly published genus (verified on LPSN): `[Ruminococcus]_gnavus_group`, `[Ruminococcus]_torques_group` -> *Mediterraneibacter*; `[Eubacterium]_hallii_group` -> *Anaerobutyricum*; `[Eubacterium]_eligens_group` -> *Lachnospira*; `[Eubacterium]_fissicatena_group` -> *Faecalicatena*. |
| Bracketed groups whose type species was not transferred (e.g. `[Eubacterium]_coprostanoligenes_group`) and family-level clusters (`Lachnospiraceae_NK4A136_group`, `UCG-002`) | Not mapped: they have no validly named genus equivalent. The consensus stops at family level when databases disagree, which is the correct outcome. Map them with `--m-synonyms-file` if your study requires it. |

## 6. Documentation

| Document | Content |
|---|---|
| [CHANGELOG.md](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/CHANGELOG.md) | Release notes |
| [lpsn_synonyms.json](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/q2_consensus_taxonomy/lpsn_synonyms.json) | The built-in LPSN/GTDB synonym cross-walk |
| [scripts/check_synonyms_lpsn.py](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/scripts/check_synonyms_lpsn.py) | Checks every synonym entry against LPSN |
| [CONTRIBUTING.md](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/CONTRIBUTING.md) | Development setup and contribution rules |

## 7. Citations

Cite this plugin, QIIME 2, the reference databases and classifiers used,
and, when nomenclature harmonization is applied, LPSN (Parte et al. 2020,
IJSEM 70:5607) and GTDB (Parks et al. 2022, NAR 50:D785).

To cite the plugin itself, see [CITATION.cff](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/CITATION.cff).

## 8. License

MIT ([LICENSE](https://github.com/LaBiOmicS/q2-consensus-taxonomy/blob/main/LICENSE)). Developed at LaBiOmicS — Laboratory of Bioinformatics and Omics Sciences, University of Mogi das Cruzes.
