"""Parsing and nomenclature harmonization of QIIME 2 taxonomy strings.

Every taxonomy string is converted to a canonical 7-rank lineage
(Domain .. Species). Missing or uninformative ranks are represented by the
empty string. Species are stored internally in the canonical binomial form
``s__Genus epithet`` (space separated) and are only rendered with the
user-requested delimiter when the consensus string is written.
"""
import json
import os
import re

RANK_PREFIXES = ('d__', 'p__', 'c__', 'o__', 'f__', 'g__', 's__')
RANK_NAMES = ('Domain', 'Phylum', 'Class', 'Order', 'Family', 'Genus',
              'Species')
N_RANKS = len(RANK_PREFIXES)
EMPTY_LINEAGE = ('',) * N_RANKS

# Recognised rank prefixes:
#   d__/p__/.../s__  -> SILVA 138+, GTDB, Greengenes2
#   k__              -> Greengenes 13_8 (kingdom == domain)
#   D_0__ .. D_6__   -> SILVA 128/132 QIIME releases
_PREFIX_RE = re.compile(r'^(?:([dkpcofgs])__|D_([0-6])__)(.*)$')
_LETTER_TO_RANK = {'d': 0, 'k': 0, 'p': 1, 'c': 2, 'o': 3, 'f': 4, 'g': 5,
                   's': 6}

# Whole-string labels meaning "no classification at all".
_UNASSIGNED_LABELS = frozenset({
    '', 'unassigned', 'unclassified', 'unknown', 'nan', 'none',
    'no hit', 'no_hit',
})

# Substrings that make a rank name uninformative (SILVA/NCBI placeholders).
_UNINFORMATIVE_SUBSTRINGS = (
    'uncultured', 'unidentified', 'unclassified', 'metagenome', 'unknown',
    'ambiguous taxa', 'ambiguous_taxa', 'unassigned',
)
_UNINFORMATIVE_EXACT = frozenset({
    'incertae sedis', 'incertae_sedis', 'bacterium', 'archaeon',
})
_UNINFORMATIVE_EPITHETS = frozenset({
    'sp', 'sp.', 'spp', 'spp.', 'bacterium', 'archaeon',
})

_BUILTIN_SYNONYMS_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'lpsn_synonyms.json')
# Opt-in: SILVA bracketed genus groups -> genus of their (transferred)
# type species. An approximation: a SILVA group may contain more species.
_SILVA_GROUPS_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'silva_group_synonyms.json')


def _is_uninformative(name):
    low = name.strip().lower()
    if not low or low in _UNINFORMATIVE_EXACT:
        return True
    return any(tok in low for tok in _UNINFORMATIVE_SUBSTRINGS)


def canonical_species(name, genus=''):
    """Return a species name (without prefix) as ``Genus epithet``.

    * ``Genus epithet`` (GTDB/GG2, possibly ``Genus_A epithet``) is kept.
    * ``Genus_epithet`` (SILVA) -> split at the first underscore only.
    * ``epithet`` alone (Greengenes 13_8) -> prefixed with ``genus``.
    Returns '' for uninformative names (``sp.``, ``uncultured`` ...).
    """
    name = name.strip()
    if _is_uninformative(name):
        return ''
    if ' ' in name:
        parts = name.split()
        canon = ' '.join(parts)
    elif '_' in name:
        g, ep = name.split('_', 1)
        canon = f'{g} {ep}' if g and ep else name.strip('_')
    elif genus:
        canon = f'{genus} {name}'
    else:
        # A bare epithet without a genus is not a species name.
        return ''
    tokens = canon.split(' ', 1)
    if len(tokens) == 2 and tokens[1].lower() in _UNINFORMATIVE_EPITHETS:
        return ''
    return canon


def render_species(taxon, delimiter):
    """Render a canonical ``s__Genus epithet`` with the chosen delimiter."""
    if delimiter == 'underscore':
        return taxon.replace(' ', '_')
    return taxon


def _species_genus(species_taxon):
    """'s__Cutibacterium acnes' -> 'Cutibacterium' ('' if not binomial).

    'Candidatus' names return '' because the first token is not a genus.
    """
    body = species_taxon[3:]
    if ' ' not in body:
        return ''
    genus = body.split(' ', 1)[0]
    if genus.lower() == 'candidatus' or genus.startswith('['):
        return ''
    return genus


# ---------------------------------------------------------------------------
# Synonym dictionaries
# ---------------------------------------------------------------------------

def _normalize_synonym_entry(old, new, source):
    old, new = str(old).strip(), str(new).strip()
    m_old, m_new = _PREFIX_RE.match(old), _PREFIX_RE.match(new)
    if not m_old or not m_new or old.startswith('D_') or new.startswith('D_'):
        raise ValueError(
            f'Invalid synonym entry in {source}: {old!r} -> {new!r}. Both '
            'names must carry a rank prefix (d__, p__, c__, o__, f__, g__, '
            's__).')
    if old[:3] != new[:3]:
        raise ValueError(
            f'Invalid synonym entry in {source}: {old!r} -> {new!r}. A '
            'synonym must map a name to another name of the same rank.')
    if old.startswith('k__'):
        old = 'd__' + old[3:]
    if new.startswith('k__'):
        new = 'd__' + new[3:]
    if old.startswith('s__'):
        old = 's__' + canonical_species(old[3:])
        new = 's__' + canonical_species(new[3:])
        if old == 's__' or new == 's__':
            raise ValueError(
                f'Invalid species synonym in {source}: {old!r} -> {new!r}.')
    return old, new


def _resolve_chains(syn):
    """Follow chains (A -> B -> C) so every key maps to its final name."""
    resolved = {}
    for start in syn:
        seen = [start]
        cur = syn[start]
        while cur in syn:
            if cur in seen:
                raise ValueError(
                    'Circular synonym definition: ' +
                    ' -> '.join(seen + [cur]))
            seen.append(cur)
            cur = syn[cur]
        resolved[start] = cur
    return resolved


def _read_json_synonyms(path):
    with open(path, 'r', encoding='utf-8-sig') as fh:
        data = json.load(fh)
    if not isinstance(data, dict):
        raise ValueError(
            f'Synonyms JSON file {path} must contain a single object mapping '
            'old names to accepted names.')
    return list(data.items())


def _read_tsv_synonyms(path):
    pairs = []
    with open(path, 'r', encoding='utf-8-sig') as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.rstrip('\r\n')
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) < 2:
                raise ValueError(
                    f'{path}, line {lineno}: expected two tab-separated '
                    'columns (old_name<TAB>accepted_name).')
            old, new = fields[0].strip(), fields[1].strip()
            # Tolerate a header line without rank prefixes.
            if (not pairs and not _PREFIX_RE.match(old)
                    and not _PREFIX_RE.match(new)):
                continue
            pairs.append((old, new))
    return pairs


def load_synonyms(synonyms_file=None, use_builtin=True, extra_pairs=None,
                  use_silva_groups=False):
    """Build the synonym dictionary.

    Precedence (later wins): built-in LPSN/GTDB cross-walk (unless
    disabled), SILVA bracketed-group map (if enabled), ``synonyms_file``
    (JSON object or two-column TSV), then
    ``extra_pairs`` (iterable of ``(old, accepted)``, e.g. from QIIME 2
    Metadata). Errors are raised instead of silently ignored.
    """
    pairs = []
    if use_builtin:
        pairs.extend((k, v, 'built-in synonyms')
                     for k, v in _read_json_synonyms(_BUILTIN_SYNONYMS_PATH))
    if use_silva_groups:
        pairs.extend((k, v, 'SILVA group synonyms')
                     for k, v in _read_json_synonyms(_SILVA_GROUPS_PATH))
    if synonyms_file:
        if not os.path.isfile(synonyms_file):
            raise FileNotFoundError(
                f'Synonyms file not found: {synonyms_file}')
        if synonyms_file.lower().endswith('.json'):
            raw = _read_json_synonyms(synonyms_file)
        else:
            raw = _read_tsv_synonyms(synonyms_file)
        pairs.extend((k, v, synonyms_file) for k, v in raw)
    if extra_pairs:
        pairs.extend((k, v, 'synonyms metadata') for k, v in extra_pairs)

    syn = {}
    for old, new, source in pairs:
        old, new = _normalize_synonym_entry(old, new, source)
        if old == new:
            syn.pop(old, None)
        else:
            syn[old] = new
    return _resolve_chains(syn)


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

class TaxonomyParser:
    """Parse taxonomy strings into harmonized 7-rank lineages (cached)."""

    def __init__(self, synonyms=None):
        self.synonyms = dict(synonyms or {})
        self._cache = {}

    def parse(self, taxon):
        if not isinstance(taxon, str):
            return EMPTY_LINEAGE
        cached = self._cache.get(taxon)
        if cached is None:
            cached = self._parse(taxon)
            self._cache[taxon] = cached
        return cached

    def _rename(self, full):
        """Apply the synonyms to a prefixed name above species rank.

        A name with a cluster suffix inherits the rename of its root while
        keeping the suffix (GTDB p__Firmicutes_A -> p__Bacillota_A).
        """
        syn = self.synonyms
        if full in syn:
            return syn[full]
        root, suffix = split_suffix(full[3:])
        if suffix and full[:3] + root in syn:
            new = syn[full[:3] + root]
            if not _COMPOSITE_RE.match(new[3:]):
                return new + suffix
        return full

    def _split(self, taxon):
        parts = [p.strip() for p in taxon.split(';')]
        parts = [p for p in parts if p]
        raw = [''] * N_RANKS
        prefixed = False
        for part in parts:
            m = _PREFIX_RE.match(part)
            if not m:
                continue
            prefixed = True
            letter, digit, name = m.groups()
            idx = _LETTER_TO_RANK[letter] if letter else int(digit)
            if not raw[idx]:          # keep first occurrence of each rank
                raw[idx] = name.strip()
        if not prefixed:
            # Prefix-less lineage ("Bacteria;Firmicutes;...") -> positional.
            for idx, name in enumerate(parts[:N_RANKS]):
                raw[idx] = name
        return raw

    def _parse(self, taxon):
        if taxon.strip().lower() in _UNASSIGNED_LABELS:
            return EMPTY_LINEAGE
        raw = self._split(taxon)
        syn = self.synonyms

        lineage = []
        for idx in range(N_RANKS - 1):
            name = raw[idx]
            if _is_uninformative(name):
                lineage.append('')
            else:
                full = RANK_PREFIXES[idx] + name
                lineage.append(self._rename(full))

        # --- species ------------------------------------------------------
        raw_genus = raw[5] if not _is_uninformative(raw[5]) else ''
        sp_name = canonical_species(raw[6], genus=raw_genus)
        if sp_name:
            species_in = 's__' + sp_name
            species = syn.get(species_in)
            if species is None and sp_name.startswith('['):
                # '[Ruminococcus] gnavus' is the same species as
                # 'Ruminococcus gnavus' (brackets flag a misapplied genus).
                species = syn.get('s__' + sp_name.replace('[', '', 1)
                                  .replace(']', '', 1))
            if species is None:
                species = species_in
            genus_in = 'g__' + raw_genus if raw_genus else ''
            genus = lineage[5]
            if species != species_in:
                # Explicit species transfer: the genus follows the species
                # (e.g. Propionibacterium acnes -> Cutibacterium acnes).
                old_g = species_in[3:].split(' ', 1)[0]
                new_g = _species_genus(species)
                same_genus = genus_in == 'g__' + old_g or (
                    # SILVA group named after this genus, e.g.
                    # g__[Ruminococcus]_gnavus_group for [Ruminococcus] sp.
                    old_g.startswith('[') and
                    genus_in.startswith('g__' + old_g + '_'))
                if new_g and old_g != new_g and (not genus_in or same_genus):
                    lineage[5] = 'g__' + new_g
            elif genus and genus_in and genus != genus_in:
                # Genus renamed by a genus-level synonym: update binomial.
                old_g = genus_in[3:]
                if sp_name.startswith(old_g + ' '):
                    species = 's__' + genus[3:] + sp_name[len(old_g):]
            if not lineage[5]:
                # A binomial implies its genus; without this, a table that
                # resolves the species but not the genus would remain
                # "compatible" with any genus during voting.
                implied = _species_genus(species)
                if implied:
                    full = 'g__' + implied
                    lineage[5] = self._rename(full)
            lineage.append(species)
        else:
            lineage.append('')

        # Intermediate gaps are kept as '' and handled by the voting step.
        return tuple(lineage)


# ---------------------------------------------------------------------------
# Relaxed matching of naming conventions (all ranks)
# ---------------------------------------------------------------------------

# Cluster suffixes of a Latin name, at any rank:
#   SILVA       Prevotella_9, Clostridium_sensu_stricto_1
#   GTDB        Streptococcus_A, Bacillota_A, Clostridium_AQ
#   Greengenes2 Blautia_A_141781, Clostridia_258483
_SUFFIX_RE = re.compile(
    r'^([A-Z][a-z]+)'
    r'(?=_)(?:_sensu_stricto)?(?:_[A-Z]{1,3})?(?:_\d+)?$')
# Greengenes2 numeric suffix on a GTDB placeholder name: CAG-74_123456.
_GG2_ID_RE = re.compile(r'^([A-Z][A-Za-z0-9-]*?)(?:_[A-Z]{1,3})?_\d{3,}$')
# Generic SILVA names whose "suffix" is the identity (Family_XI != Family_XIII)
_GENERIC_ROOTS = frozenset({'Family', 'Order', 'Class', 'Subgroup', 'Group',
                            'Incertae'})
# SILVA composite taxa: Escherichia-Shigella,
#   Burkholderia-Caballeronia-Paraburkholderia,
#   Peptostreptococcales-Tissierellales
_COMPOSITE_RE = re.compile(r'^[A-Z][a-z]+(?:-[A-Z][a-z]+)+$')


def name_root(name):
    """Name without SILVA/GTDB/Greengenes2 cluster suffixes ('' prefix)."""
    m = _SUFFIX_RE.match(name)
    if m and m.group(1) not in _GENERIC_ROOTS:
        return m.group(1)
    m = _GG2_ID_RE.match(name)
    if m and m.group(1) not in _GENERIC_ROOTS:
        return m.group(1)
    return name


# Backwards-compatible alias.
_genus_root = name_root


def split_suffix(name):
    """('Bacillota', '_A') for 'Bacillota_A'; (name, '') without suffix."""
    root = name_root(name)
    if root != name and name.startswith(root):
        return root, name[len(root):]
    return name, ''


def taxon_keys(taxon):
    """Matching keys of a prefixed taxon (any rank above species) in
    relaxed mode.

    * ``g__Escherichia-Shigella`` -> {g__Escherichia, g__Shigella}
    * ``g__Prevotella_9`` / ``g__Prevotella_A`` -> {g__Prevotella}
    * ``p__Bacillota_A`` / ``c__Clostridia_258483`` -> their root name
    * anything else (including bracketed names such as
      ``[Ruminococcus]_torques_group``, whose genus name is known to be
      misapplied, and family-level clusters such as
      ``Lachnospiraceae_NK4A136_group``) -> {itself}
    """
    prefix, name = taxon[:3], taxon[3:]
    if _COMPOSITE_RE.match(name):
        return frozenset(prefix + part for part in name.split('-'))
    return frozenset({prefix + name_root(name)})


genus_keys = taxon_keys


def species_key(taxon):
    """Relaxed key of a canonical ``s__Genus epithet`` taxon.

    The genus token loses SILVA/GTDB cluster suffixes
    (``s__Prevotella_A copri`` -> ``s__Prevotella copri``).
    """
    body = taxon[3:]
    if ' ' not in body:
        return taxon
    genus, epithet = body.split(' ', 1)
    return f's__{name_root(genus)} {epithet}'
