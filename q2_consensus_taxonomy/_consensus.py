"""Lineage-consistent majority voting with LCA truncation."""
import os
from collections import Counter
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

try:  # QIIME 2 is optional for the pure-Python algorithm and its tests.
    from qiime2 import Metadata
except ImportError:  # pragma: no cover
    Metadata = object

from q2_consensus_taxonomy._taxonomy import (
    EMPTY_LINEAGE, N_RANKS, RANK_NAMES, TaxonomyParser, load_synonyms,
    render_species, species_key, taxon_keys,
)

UNASSIGNED = 'Unassigned'
UNCLASSIFIED_HANDLING = ('ignore_missing', 'strict')
SPECIES_DELIMITERS = ('space', 'underscore')
GENUS_MATCHING = ('relaxed', 'exact')
VOTE_WEIGHTING = ('confidence', 'equal')
OUTPUT_COLUMNS = ['Taxon', 'Confidence', 'Resolution', 'Alternatives']

# Sentinel votes (cannot collide with real names, which carry a prefix).
_UNCLASSIFIED_VOTE = '\x00unclassified'
_CONFLICT_VOTE = '\x00conflicting-lineage'
_EPS = 1e-9
_MIN_WEIGHT = 1e-3
# Below this many features the process-pool overhead is not worth it.
_MIN_FEATURES_FOR_PARALLEL = 5000


def _exact_keys(rank, value):
    return (value,)


@lru_cache(maxsize=None)
def _relaxed_keys(rank, value):
    if rank == 6:
        return (species_key(value),)
    keys = taxon_keys(value)
    if len(keys) > 1:
        # A composite taxon also competes as itself, so that it can win
        # when no table resolves it to one of its members.
        keys = keys | {value}
    return tuple(sorted(keys))


def _align_species_genus(species, genus):
    """Write the species with the reported genus name when they only
    differ by a cluster suffix (g__Mediterraneibacter +
    s__Mediterraneibacter_A gnavus -> s__Mediterraneibacter gnavus)."""
    body = species[3:]
    if ' ' not in body:
        return species
    sp_genus, epithet = body.split(' ', 1)
    g = genus[3:]
    if sp_genus != g and species_key(species) == species_key(
            f's__{g} {epithet}'):
        return f's__{g} {epithet}'
    return species


def _reported_name(supporters, winner, composite, rank, keep_suffixes=True):
    """Name written for a winning key given the names that supported it.

    With ``keep_suffixes=False`` (relaxed mode default) the matching key is
    written, i.e. the name without SILVA/GTDB/Greengenes2 cluster suffixes,
    so every feature is reported in the same nomenclature whatever
    databases supported it. Otherwise: the original name when all
    supporters agree, else the longest suffix-wise common name that still
    contains the winner (g__Blautia_A + g__Blautia_A_141781 ->
    g__Blautia_A; g__Prevotella_9 + g__Prevotella_A -> g__Prevotella).
    """
    if not keep_suffixes:
        return winner
    if len(supporters) == 1:
        return next(iter(supporters))
    if composite or rank == 6:
        return winner
    common = None
    for name in supporters:
        parts = name.split('_')
        if common is None:
            common = parts
            continue
        n = 0
        while n < min(len(common), len(parts)) and common[n] == parts[n]:
            n += 1
        common = common[:n]
    shared = '_'.join(common or [])
    if shared.startswith(winner) and len(shared) > len(winner):
        return shared
    return winner


def _is_composite(rank, key, keys_of):
    return len(keys_of(rank, key)) > 1


def _display_key(rank, value, keys_of):
    """Key under which a single vote is listed as a candidate."""
    keys = keys_of(rank, value)
    return value if len(keys) > 1 else keys[0]


def _passes(weight, n_tables, total, min_majority, min_votes):
    return (n_tables >= min_votes
            and weight / total + _EPS >= min_majority)


def _pick_winner(votes, rank, keys_of, min_majority, min_votes):
    """Return ``(winner, support_weight)`` or ``(None, 0.0)``.

    ``votes`` is a list of ``(keys, weight)``. Thresholds use the summed
    weight (``min_majority``) and the number of tables (``min_votes``).

    1. The heaviest simple key wins if it is unique, is not a sentinel
       and passes the thresholds.
    2. Otherwise (relaxed mode only) a composite taxon may win: its
       support is every vote contained in it (g__Escherichia,
       g__Shigella and g__Escherichia-Shigella all support
       g__Escherichia-Shigella) and it must outweigh every rival outside
       it, so a tie never produces a consensus.
    """
    total = sum(w for _, w in votes)
    weight, n_tables = {}, Counter()
    for ks, w in votes:
        for k in ks:
            weight[k] = weight.get(k, 0.0) + w
            n_tables[k] += 1
    simple = {k: c for k, c in weight.items()
              if not _is_composite(rank, k, keys_of)}
    if simple:
        top = max(simple.values())
        tied = [k for k, c in simple.items() if c >= top - _EPS]
        if (len(tied) == 1 and not tied[0].startswith('\x00')
                and _passes(top, n_tables[tied[0]], total, min_majority,
                            min_votes)):
            return tied[0], top

    candidates = []
    for comp in weight:
        if not _is_composite(rank, comp, keys_of):
            continue
        members = set(keys_of(rank, comp))
        inside = [w for ks, w in votes if ks <= members]
        support = sum(inside)
        rival = max((c for k, c in simple.items() if k not in members),
                    default=0.0)
        if support > rival + _EPS and _passes(
                support, len(inside), total, min_majority, min_votes):
            candidates.append((support, comp))
    if candidates:
        candidates.sort(reverse=True)
        if (len(candidates) == 1
                or candidates[0][0] > candidates[1][0] + _EPS):
            return candidates[0][1], candidates[0][0]
    return None, 0.0


def consensus_call(lineages, min_majority, strict, min_votes=1,
                   relaxed=False, weights=None, keep_suffixes=True):
    """Vote rank by rank, keeping the result a single consistent lineage.

    Parameters
    ----------
    lineages : list of 7-tuples
        One harmonized lineage per voting taxonomy ('' = unresolved rank).
    min_majority : float
        Minimum fraction of the (weighted) votes cast at a rank that the
        winning taxon must receive.
    strict : bool
        If True, unresolved ranks are counted as "unclassified" votes;
        otherwise they abstain.
    min_votes : int
        Minimum number of tables that must support the winning taxon. Guards
        against a single table deciding deep ranks when the others abstain.
    relaxed : bool
        Relaxed name matching at every rank: SILVA composite taxa are
        compatible with their members (g__Escherichia-Shigella ~
        g__Escherichia) and SILVA/GTDB/Greengenes2 cluster suffixes are
        ignored (g__Prevotella_9 ~ g__Prevotella_A ~ g__Prevotella,
        p__Bacillota_A ~ p__Bacillota, c__Clostridia_258483 ~
        c__Clostridia), also in species names.
    weights : list of float, optional
        Weight of each table's vote (e.g. the classifier confidence).
        Defaults to 1 for every table.
    keep_suffixes : bool
        Relaxed mode only: write cluster suffixes shared by the supporters
        (True) or always write the suffix-free name (False).

    Returns
    -------
    dict
        ``taxa`` (consensus taxa from Domain downwards), ``supports``
        (weighted support of each), ``alternatives`` (list of
        ``(name, support)``: the candidates at the rank where resolution
        stopped, or the minority species when the lineage is complete) and
        ``resolution`` (deepest rank name, ``<Rank>-group`` when several
        candidates remain at the next rank, or ``Unassigned``).

    Rules
    -----
    * Each table casts one (weighted) vote per rank. The winner must be
      unique (ties never produce a consensus), reach ``min_majority`` of the
      weight cast at that rank and be supported by at least ``min_votes``
      tables.
    * A taxonomy that contradicts the consensus at a higher rank is no
      longer a valid supporter of any lower-rank taxon: its later votes are
      counted as dissent, so the result never mixes incompatible lineages.
    * Voting stops at the first rank without a consensus (LCA).
    * Relaxed mode prefers the most specific compatible taxon and falls back
      to a composite taxon.
    """
    keys_of = _relaxed_keys if relaxed else _exact_keys
    keep = keep_suffixes or not relaxed
    conflict = frozenset({_CONFLICT_VOTE})
    unclassified = frozenset({_UNCLASSIFIED_VOTE})
    n = len(lineages)
    if weights is None:
        weights = [1.0] * n
    compatible = [True] * n
    supports, winners = [], []
    stop_candidates = None   # (rank, {display_key: [weight, names]}, total)

    for r in range(N_RANKS):
        votes = []
        candidates = {}
        for i, lineage in enumerate(lineages):
            value = lineage[r]
            w = weights[i]
            if not compatible[i]:
                if value or strict:
                    votes.append((conflict, w))
            elif value:
                votes.append((frozenset(keys_of(r, value)), w))
                entry = candidates.setdefault(
                    _display_key(r, value, keys_of), [0.0, set()])
                entry[0] += w
                entry[1].add(value)
            elif strict:
                votes.append((unclassified, w))
        if not votes:
            break
        total = sum(w for _, w in votes)
        stop_candidates = (r, candidates, total)

        winner, support = _pick_winner(votes, r, keys_of, min_majority,
                                       min_votes)
        if winner is None:
            break
        stop_candidates = None

        members = set(keys_of(r, winner))
        composite = _is_composite(r, winner, keys_of)
        supporters = {}
        for i, lineage in enumerate(lineages):
            value = lineage[r]
            if not (compatible[i] and value):
                continue
            keys = set(keys_of(r, value))
            if winner in keys or (composite and keys <= members):
                supporters[i] = value
            else:
                compatible[i] = False

        winners.append((winner, composite, supporters, candidates, total))
        supports.append(support / total)

    # Names are chosen once the lineage is fixed, from the tables that
    # support it to the end (a table that supported p__Bacillota but was
    # discarded at class rank must not shape the reported phylum name).
    taxa = []
    for r, (winner, composite, supporters, _, _) in enumerate(winners):
        names = ({v for i, v in supporters.items() if compatible[i]}
                 or set(supporters.values()))
        name = _reported_name(names, winner, composite, r, keep)
        if relaxed and r == 6:
            name = _align_species_genus(name, taxa[5])
        taxa.append(name)

    def _listing(rank, candidates, total, exclude=()):
        out = []
        for key, (w, names) in candidates.items():
            if key in exclude:
                continue
            name = _reported_name(names, key,
                                  _is_composite(rank, key, keys_of), rank,
                                  keep)
            if relaxed and rank == 6 and len(taxa) >= 6:
                name = _align_species_genus(name, taxa[5])
            out.append((name, w / total))
        out.sort(key=lambda x: (-x[1], x[0]))
        return out

    if stop_candidates is not None:
        alternatives = _listing(*stop_candidates)
    elif len(winners) == N_RANKS:
        winner, _, _, candidates, total = winners[-1]
        alternatives = _listing(N_RANKS - 1, candidates, total,
                                exclude={winner})
    else:
        alternatives = []

    if not taxa:
        resolution = UNASSIGNED
    elif (stop_candidates is not None and len(alternatives) > 1):
        resolution = f'{RANK_NAMES[len(taxa)]}-group'
    else:
        resolution = RANK_NAMES[len(taxa) - 1]

    return {'taxa': taxa, 'supports': supports,
            'alternatives': alternatives, 'resolution': resolution}


def consensus_lineage(lineages, min_majority, strict, min_votes=1,
                      relaxed=False, weights=None, keep_suffixes=True):
    """``(taxa, supports)`` of :func:`consensus_call`."""
    res = consensus_call(lineages, min_majority, strict, min_votes, relaxed,
                         weights, keep_suffixes)
    return res['taxa'], res['supports']


def _render(taxon, species_delimiter):
    if taxon.startswith('s__'):
        return render_species(taxon, species_delimiter)
    return taxon


def _format_record(res, species_delimiter):
    taxa, supports = res['taxa'], res['supports']
    alternatives = ' | '.join(
        f'{_render(name, species_delimiter)} [{w:.2f}]'
        for name, w in res['alternatives'])
    if not taxa:
        return UNASSIGNED, 0.0, res['resolution'], alternatives
    taxa = [_render(t, species_delimiter) for t in taxa]
    # The weakest supported rank bounds the reliability of the lineage.
    return ('; '.join(taxa), round(min(supports), 4), res['resolution'],
            alternatives)


def _process_chunk(args):
    feature_votes, opts = args
    out = []
    for lineages, weights in feature_votes:
        res = consensus_call(
            lineages, opts['min_majority'], opts['strict'],
            opts['min_votes'], opts['relaxed'], weights,
            opts['keep_suffixes'])
        out.append(_format_record(res, opts['species_delimiter']))
    return out


def _as_taxonomy_frame(df, position):
    if not isinstance(df, pd.DataFrame):
        raise TypeError(f'Input taxonomy #{position} is not a DataFrame.')
    if 'Feature ID' in df.columns:
        df = df.set_index('Feature ID')
    if 'Taxon' not in df.columns:
        raise ValueError(
            f"Input taxonomy #{position} has no 'Taxon' column.")
    if df.index.has_duplicates:
        dups = df.index[df.index.duplicated()].unique()[:5].tolist()
        raise ValueError(
            f'Input taxonomy #{position} contains duplicated feature IDs: '
            f'{dups}')
    return df


def _metadata_synonym_pairs(synonyms):
    """(old, accepted) pairs from a qiime2.Metadata (IDs = old names)."""
    df = synonyms.to_dataframe()
    if 'accepted_name' in df.columns:
        column = df['accepted_name']
    elif df.shape[1] == 1:
        column = df.iloc[:, 0]
    else:
        raise ValueError(
            "Synonyms metadata must have a single column or a column named "
            "'accepted_name' (IDs are the names to be replaced).")
    return [(old, new) for old, new in column.items()
            if isinstance(new, str) and new.strip()]


def _validate_params(min_majority, min_confidence, unclassified_handling,
                     species_delimiter, n_jobs, min_votes,
                     genus_matching='relaxed', vote_weighting='confidence'):
    if not 0.5 <= min_majority <= 1.0:
        raise ValueError('min_majority must be between 0.5 and 1.0.')
    if not 0.0 <= min_confidence <= 1.0:
        raise ValueError('min_confidence must be between 0.0 and 1.0.')
    if unclassified_handling not in UNCLASSIFIED_HANDLING:
        raise ValueError(
            f'Invalid unclassified_handling {unclassified_handling!r}; '
            f'choose one of {UNCLASSIFIED_HANDLING}.')
    if species_delimiter not in SPECIES_DELIMITERS:
        raise ValueError(
            f'Invalid species_delimiter {species_delimiter!r}; choose one '
            f'of {SPECIES_DELIMITERS}.')
    if genus_matching not in GENUS_MATCHING:
        raise ValueError(
            f'Invalid genus_matching {genus_matching!r}; choose one of '
            f'{GENUS_MATCHING}.')
    if vote_weighting not in VOTE_WEIGHTING:
        raise ValueError(
            f'Invalid vote_weighting {vote_weighting!r}; choose one of '
            f'{VOTE_WEIGHTING}.')
    if n_jobs < 0:
        raise ValueError('n_jobs must be >= 0 (0 = all available CPUs).')
    if min_votes < 1:
        raise ValueError('min_votes must be >= 1.')


def vote_consensus(taxonomies: pd.DataFrame,
                   min_majority: float = 0.5,
                   min_confidence: float = 0.0,
                   unclassified_handling: str = 'ignore_missing',
                   min_votes: int = 1,
                   genus_matching: str = 'relaxed',
                   vote_weighting: str = 'confidence',
                   keep_suffixes: bool = False,
                   synonyms: Metadata = None,
                   synonyms_file: str = None,
                   use_builtin_synonyms: bool = True,
                   use_silva_group_synonyms: bool = False,
                   species_delimiter: str = 'space',
                   n_jobs: int = 1) -> pd.DataFrame:
    """Build a consensus taxonomy from several FeatureData[Taxonomy] tables.

    Parameters
    ----------
    taxonomies : list of pd.DataFrame
        Taxonomy tables (index or column 'Feature ID', column 'Taxon' and,
        optionally, 'Confidence').
    min_majority : float
        Fraction of the votes at a rank the winning taxon must reach.
    min_confidence : float
        Input assignments whose classifier 'Confidence' is below this value
        are treated as unclassified. Missing/negative confidences (e.g. -1,
        "confidence disabled") are always accepted.
    unclassified_handling : {'ignore_missing', 'strict'}
        'ignore_missing': unresolved ranks (and features missing from a
        table) abstain. 'strict': they count as "unclassified" votes.
    min_votes : int
        Minimum number of tables supporting the winner at each rank.
    genus_matching : {'relaxed', 'exact'}
        'relaxed': at every rank, SILVA composite taxa
        (Escherichia-Shigella) support each member and
        SILVA/GTDB/Greengenes2 cluster suffixes (Prevotella_9,
        Prevotella_A, Bacillota_A, Clostridia_258483) are ignored.
        'exact': names must match exactly.
    vote_weighting : {'confidence', 'equal'}
        'confidence': each table's vote weighs its classifier 'Confidence'
        for that feature (missing, negative or > 1 values weigh 1).
        'equal': one vote per table.
    keep_suffixes : bool
        Relaxed mode: write the cluster suffixes shared by the supporting
        tables (g__Blautia_A). Off by default, so that every feature is
        reported in the same suffix-free nomenclature (g__Blautia,
        p__Bacillota) whatever databases supported it.
    synonyms : qiime2.Metadata, optional
        Extra synonyms (IDs = old names, column 'accepted_name'). Preferred
        over ``synonyms_file`` because its content is stored in provenance.
    synonyms_file : str, optional
        JSON object or two-column TSV of ``old<TAB>accepted`` names. Only the
        path is recorded in provenance, not the file content.
    use_builtin_synonyms : bool
        Apply the built-in LPSN/GTDB cross-walk.
    use_silva_group_synonyms : bool
        Map SILVA bracketed groups to the current genus of their type
        species (e.g. [Ruminococcus]_gnavus_group -> Mediterraneibacter).
        Approximate: a SILVA group may contain other species.
    species_delimiter : {'space', 'underscore'}
        Separator between genus and epithet in the output species names.
    n_jobs : int
        Worker processes (0 = all CPUs).

    Returns
    -------
    pd.DataFrame
        Columns 'Taxon', 'Confidence' (weighted fraction of agreeing votes
        at the weakest supported rank), 'Resolution' (deepest consensus
        rank; '<Rank>-group' when several candidates remain at the next
        rank; 'Unassigned') and 'Alternatives' (candidate taxa at the rank
        where resolution stopped, or minority species of a complete
        lineage, with their weighted support).
    """
    if isinstance(taxonomies, pd.DataFrame):
        taxonomies = [taxonomies]
    taxonomies = list(taxonomies or [])
    if not taxonomies:
        raise ValueError('At least one taxonomy table must be provided.')
    _validate_params(min_majority, min_confidence, unclassified_handling,
                     species_delimiter, n_jobs, min_votes, genus_matching,
                     vote_weighting)
    strict = unclassified_handling == 'strict'

    extra = _metadata_synonym_pairs(synonyms) if synonyms is not None else None
    parser = TaxonomyParser(load_synonyms(synonyms_file,
                                          use_builtin=use_builtin_synonyms,
                                          extra_pairs=extra,
                                          use_silva_groups=(
                                              use_silva_group_synonyms)))

    # Parse every table into {feature_id: lineage}; keep first-seen order.
    per_table = []
    feature_order = {}
    for pos, df in enumerate(taxonomies, start=1):
        df = _as_taxonomy_frame(df, pos)
        taxa = df['Taxon']
        if 'Confidence' in df.columns:
            conf = pd.to_numeric(df['Confidence'], errors='coerce')
        else:
            conf = pd.Series(float('nan'), index=df.index)
        valid = conf.notna() & (conf >= 0) & (conf <= 1)
        low = valid & (conf < min_confidence)
        if vote_weighting == 'confidence':
            # Floor keeps a 0.0-confidence vote from emptying the total.
            weight = conf.where(valid, 1.0).clip(lower=_MIN_WEIGHT)
        else:
            weight = pd.Series(1.0, index=df.index)
        lineages = {}
        for fid, taxon, is_low, w in zip(df.index, taxa, low, weight):
            fid = str(fid)
            lineage = EMPTY_LINEAGE if is_low else parser.parse(taxon)
            lineages[fid] = (lineage, float(w))
            feature_order.setdefault(fid, None)
        per_table.append(lineages)

    features = list(feature_order)
    feature_votes = []
    for fid in features:
        if strict:
            votes = [t.get(fid, (EMPTY_LINEAGE, 1.0)) for t in per_table]
        else:
            votes = [t[fid] for t in per_table if fid in t]
        feature_votes.append(([lin for lin, _ in votes],
                              [w for _, w in votes]))

    opts = {'min_majority': min_majority, 'strict': strict,
            'min_votes': min_votes, 'relaxed': genus_matching == 'relaxed',
            'species_delimiter': species_delimiter,
            'keep_suffixes': keep_suffixes}
    cpus = os.cpu_count() or 1
    workers = cpus if n_jobs == 0 else min(n_jobs, cpus)
    if workers == 1 or len(features) < _MIN_FEATURES_FOR_PARALLEL:
        records = _process_chunk((feature_votes, opts))
    else:
        size = -(-len(feature_votes) // (workers * 4))
        tasks = [(feature_votes[i:i + size], opts)
                 for i in range(0, len(feature_votes), size)]
        records = []
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for chunk in pool.map(_process_chunk, tasks):
                records.extend(chunk)

    result = pd.DataFrame(records, columns=OUTPUT_COLUMNS,
                          index=pd.Index(features, name='Feature ID'))
    result['Confidence'] = result['Confidence'].astype(float)
    return result
