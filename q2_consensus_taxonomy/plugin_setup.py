import qiime2.plugin
from qiime2.plugin import (
    Bool, Choices, Float, Int, List, Metadata, Range, Str,
)
from q2_types.feature_data import FeatureData, Taxonomy

import q2_consensus_taxonomy
from q2_consensus_taxonomy._consensus import (
    GENUS_MATCHING, SPECIES_DELIMITERS, UNCLASSIFIED_HANDLING, VOTE_WEIGHTING,
    vote_consensus,
)
from q2_consensus_taxonomy._visualizer import summarize_consensus

citations = qiime2.plugin.Citations.load(
    'citations.bib', package='q2_consensus_taxonomy')

plugin = qiime2.plugin.Plugin(
    name='consensus-taxonomy',
    version=q2_consensus_taxonomy.__version__,
    website='https://labiomics.github.io/q2-consensus-taxonomy/',
    package='q2_consensus_taxonomy',
    citations=[citations['q2-consensus-taxonomy-2026']],
    description=(
        'Combines taxonomy assignments obtained against different reference '
        'databases (SILVA, Greengenes2, GTDB, HOMD, GSR-DB, ...) into one '
        'consensus taxonomy using lineage-consistent majority voting, LCA '
        'truncation and LPSN/GTDB nomenclature harmonization.'),
    short_description='Multi-database consensus taxonomy for QIIME 2.',
)

plugin.methods.register_function(
    function=vote_consensus,
    inputs={'taxonomies': List[FeatureData[Taxonomy]]},
    parameters={
        'min_majority': Float % Range(0.5, 1.0, inclusive_end=True),
        'min_confidence': Float % Range(0.0, 1.0, inclusive_end=True),
        'unclassified_handling': Str % Choices(*UNCLASSIFIED_HANDLING),
        'min_votes': Int % Range(1, None),
        'genus_matching': Str % Choices(*GENUS_MATCHING),
        'vote_weighting': Str % Choices(*VOTE_WEIGHTING),
        'keep_suffixes': Bool,
        'synonyms': Metadata,
        'synonyms_file': Str,
        'use_builtin_synonyms': Bool,
        'use_silva_group_synonyms': Bool,
        'species_delimiter': Str % Choices(*SPECIES_DELIMITERS),
        'n_jobs': Int % Range(0, None),
    },
    outputs=[('consensus_taxonomy', FeatureData[Taxonomy])],
    input_descriptions={
        'taxonomies': 'Two or more taxonomy assignments of the same '
                      'features, each obtained with a different reference '
                      'database or classifier.',
    },
    parameter_descriptions={
        'min_majority': 'Minimum fraction of the votes cast at a rank that '
                        'the winning taxon must receive. Ties never produce '
                        'a consensus.',
        'min_confidence': 'Input assignments whose classifier confidence is '
                          'below this value are treated as unclassified. '
                          'Missing or negative confidences are accepted.',
        'unclassified_handling': '"ignore_missing": unresolved ranks and '
                                 'features absent from a taxonomy abstain. '
                                 '"strict": they count as "unclassified" '
                                 'votes against resolved taxa.',
        'min_votes': 'Minimum number of input taxonomies that must support '
                     'the winning taxon at each rank. With '
                     '"ignore_missing", values >= 2 prevent a single '
                     'database from deciding ranks the others leave '
                     'unresolved.',
        'genus_matching': '"relaxed": at every rank, SILVA composite taxa '
                          'support each member (Escherichia-Shigella counts '
                          'for Escherichia and for Shigella) and '
                          'SILVA/GTDB/Greengenes2 cluster suffixes are '
                          'ignored (Prevotella_9, Prevotella_A and '
                          'Prevotella match; so do Bacillota_A and '
                          'Bacillota, Clostridia_258483 and Clostridia; '
                          'see keep-suffixes for the reported name). '
                          '"exact": names must be identical.',
        'vote_weighting': '"confidence": each input votes with the '
                          'classifier confidence of its assignment, so '
                          'weak assignments (e.g. species-level calls on a '
                          'region that cannot separate species) count '
                          'less; missing, negative or > 1 confidences '
                          'weigh 1. "equal": one vote per input.',
        'keep_suffixes': 'Relaxed matching only. False (default): names are '
                         'written without cluster suffixes (g__Blautia, '
                         'p__Bacillota), so all features share one '
                         'nomenclature whatever databases supported them. '
                         'True: suffixes shared by all supporting inputs '
                         'are kept (g__Blautia_A); use only when every '
                         'input follows the GTDB nomenclature.',
        'synonyms': 'Extra nomenclature synonyms as QIIME 2 metadata: IDs '
                    'are the names to replace (with rank prefix, e.g. '
                    'g__Foo) and the column "accepted_name" (or the only '
                    'column) holds the accepted name. Recorded in '
                    'provenance; preferred over synonyms-file. Overrides '
                    'the built-in cross-walk and synonyms-file.',
        'synonyms_file': 'Path to a JSON object or two-column TSV '
                         '(old_name<TAB>accepted_name, rank prefixes '
                         'required) with extra synonyms. Only the path, not '
                         'the content, is recorded in provenance; prefer '
                         '--m-synonyms-file.',
        'use_builtin_synonyms': 'Apply the built-in LPSN/GTDB synonym '
                                'cross-walk.',
        'use_silva_group_synonyms': 'Map SILVA bracketed groups to the '
                                    'current genus of their type species '
                                    '(e.g. [Ruminococcus]_gnavus_group -> '
                                    'Mediterraneibacter). Approximate: a '
                                    'SILVA group may include other species. '
                                    'Species-level assignments such as '
                                    '[Ruminococcus] gnavus are always '
                                    'transferred, independently of this '
                                    'option.',
        'species_delimiter': 'Separator between genus and epithet in output '
                             'species names: "space" (s__Cutibacterium '
                             'acnes) or "underscore" '
                             '(s__Cutibacterium_acnes).',
        'n_jobs': 'Number of worker processes (0 = all available CPUs).',
    },
    output_descriptions={
        'consensus_taxonomy': 'Consensus taxonomy. "Confidence": weighted '
                              'fraction of agreeing votes at the weakest '
                              'supported rank (agreement between inputs, '
                              'not a probability of correctness). '
                              '"Resolution": deepest consensus rank, or '
                              '"<Rank>-group" when several candidates '
                              'remain at the next rank (e.g. '
                              '"Species-group"). "Alternatives": candidate '
                              'taxa at the rank where resolution stopped '
                              '(or minority species of a complete lineage) '
                              'with their weighted support.',
    },
    name='Multi-database consensus taxonomy',
    description=(
        'Votes rank by rank (Domain to Species) over harmonized lineages. '
        'A taxonomy that disagrees with the consensus at a higher rank '
        'counts as dissent at all lower ranks, so the output is always a '
        'single consistent lineage, truncated at the lowest rank that '
        'reaches the majority threshold (LCA).'),
    citations=[citations['parte2020lpsn'], citations['parks2022gtdb']],
)

plugin.visualizers.register_function(
    function=summarize_consensus,
    inputs={'taxonomy': FeatureData[Taxonomy]},
    parameters={},
    input_descriptions={'taxonomy': 'Consensus taxonomy to summarize.'},
    parameter_descriptions={},
    name='Summarize consensus taxonomy',
    description=('Interactive, self-contained summary of assignment depth '
                 'and consensus support, with a searchable table and TSV '
                 'export.'),
)
