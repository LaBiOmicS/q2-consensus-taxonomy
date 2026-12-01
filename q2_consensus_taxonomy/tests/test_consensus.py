import unittest

import pandas as pd

import itertools
import random

from q2_consensus_taxonomy._consensus import consensus_lineage, vote_consensus
from q2_consensus_taxonomy._taxonomy import RANK_PREFIXES


def tax(rows, conf=None):
    df = pd.DataFrame({'Taxon': list(rows.values())},
                      index=pd.Index(list(rows), name='Feature ID'))
    if conf is not None:
        df['Confidence'] = conf
    return df


STREP = ('d__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; '
         'f__Streptococcaceae; g__Streptococcus')


class TestVoteConsensus(unittest.TestCase):

    def test_unanimous(self):
        res = vote_consensus([tax({'A': STREP}), tax({'A': STREP})])
        self.assertEqual(res.loc['A', 'Taxon'], STREP)
        self.assertEqual(res.loc['A', 'Confidence'], 1.0)
        self.assertEqual(res.index.name, 'Feature ID')

    def test_tie_never_wins(self):
        # 1 vs 1 at genus with min_majority=0.5 used to pick arbitrarily.
        a = tax({'A': 'd__Bacteria; p__Bacillota; g__Veillonella'})
        b = tax({'A': 'd__Bacteria; p__Bacillota; g__Dialister'})
        res = vote_consensus([a, b], min_majority=0.5)
        # ranks c/o/f are empty in both -> stop before genus anyway
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__Bacillota')
        a = tax({'A': 'd__Bacteria; p__Bacillota'})
        b = tax({'A': 'd__Bacteria; p__Pseudomonadota'})
        res = vote_consensus([a, b], min_majority=0.5)
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria')

    def test_majority_and_lca(self):
        base = ('d__Bacteria; p__Bacillota; c__Negativicutes; '
                'o__Veillonellales; f__Veillonellaceae; ')
        tables = [tax({'A': base + 'g__Veillonella'}),
                  tax({'A': base + 'g__Veillonella'}),
                  tax({'A': base + 'g__Dialister'})]
        res = vote_consensus(tables, min_majority=0.6)
        self.assertEqual(res.loc['A', 'Taxon'], base + 'g__Veillonella')
        self.assertAlmostEqual(res.loc['A', 'Confidence'], 0.6667)
        res = vote_consensus(tables, min_majority=0.7)
        self.assertEqual(res.loc['A', 'Taxon'], base.rstrip('; '))

    def test_lineage_consistency(self):
        # Two tables disagree at phylum; the losing table must not support
        # a lower-rank taxon of a different lineage.
        t1 = tax({'A': 'd__Bacteria; p__X; c__X1'})
        t2 = tax({'A': 'd__Bacteria; p__X'})
        t3 = tax({'A': 'd__Bacteria; p__Y; c__Y1'})
        res = vote_consensus([t1, t2, t3], min_majority=0.5)
        # class votes: c__X1 (1) vs conflict (1) -> tie -> stop at phylum
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__X')

    def test_species_delimiter_and_synonyms(self):
        silva = tax({'A': 'd__Bacteria; p__Actinobacteriota; '
                          'c__Actinobacteria; o__Propionibacteriales; '
                          'f__Propionibacteriaceae; g__Cutibacterium; '
                          's__Cutibacterium_acnes'})
        gg2 = tax({'A': 'd__Bacteria; p__Actinomycetota; c__Actinomycetia; '
                        'o__Propionibacteriales; f__Propionibacteriaceae; '
                        'g__Propionibacterium; s__Propionibacterium acnes'})
        expected = ('d__Bacteria; p__Actinomycetota; c__Actinomycetes; '
                    'o__Propionibacteriales; f__Propionibacteriaceae; '
                    'g__Cutibacterium; s__Cutibacterium{}acnes')
        res = vote_consensus([silva, gg2])
        self.assertEqual(res.loc['A', 'Taxon'], expected.format(' '))
        res = vote_consensus([silva, gg2], species_delimiter='underscore')
        self.assertEqual(res.loc['A', 'Taxon'], expected.format('_'))

    def test_min_votes(self):
        # Only one of three tables resolves below phylum.
        t1 = tax({'A': STREP})
        t2 = tax({'A': 'd__Bacteria; p__Bacillota'})
        t3 = tax({'A': 'd__Bacteria; p__Bacillota'})
        res = vote_consensus([t1, t2, t3])
        self.assertEqual(res.loc['A', 'Taxon'], STREP)
        res = vote_consensus([t1, t2, t3], min_votes=2)
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__Bacillota')
        with self.assertRaises(ValueError):
            vote_consensus([t1], min_votes=0)

    def test_lineage_invariants_random(self):
        # Property test: every consensus taxon is supported by a table that
        # does not contradict any higher consensus rank, and every support
        # reaches min_majority.
        rng = random.Random(0)

        def lineage():
            out, path = [], ''
            for prefix in RANK_PREFIXES:
                v = rng.choice(['', 'A', 'B']) if rng.random() < .8 else ''
                path += v or '-'
                out.append(prefix + path if v else '')
            return tuple(out)

        for _ in range(3000):
            lins = [lineage() for _ in range(rng.randint(1, 5))]
            for strict, mm, relaxed in itertools.product(
                    (False, True), (0.5, 0.67, 1.0), (False, True)):
                if True:
                    taxa, sup = consensus_lineage(lins, mm, strict,
                                                  relaxed=relaxed)
                    self.assertTrue(all(s >= mm - 1e-9 for s in sup))
                    if taxa:
                        self.assertTrue(any(
                            all(lin[i] in ('', t) for i, t in
                                enumerate(taxa)) and lin[len(taxa) - 1]
                            for lin in lins))

    def test_relaxed_genus_matching(self):
        fam = ('d__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; '
               'o__Enterobacterales; f__Enterobacteriaceae; ')
        silva = tax({'A': fam + 'g__Escherichia-Shigella; '
                    's__Escherichia_coli'})
        gtdb = tax({'A': fam + 'g__Escherichia; s__Escherichia coli'})
        res = vote_consensus([silva, gtdb])
        self.assertEqual(res.loc['A', 'Taxon'],
                         fam + 'g__Escherichia; s__Escherichia coli')
        self.assertEqual(res.loc['A', 'Confidence'], 1.0)
        res = vote_consensus([silva, gtdb], genus_matching='exact')
        self.assertEqual(res.loc['A', 'Taxon'], fam.rstrip('; '))

    def test_relaxed_composite_without_member_votes(self):
        # Only composite votes: the composite itself is reported (as in
        # exact mode), never an arbitrary member.
        fam = 'd__Bacteria; p__P; c__C; o__O; f__F; '
        es = tax({'A': fam + 'g__Escherichia-Shigella'})
        prev = tax({'A': fam + 'g__Prevotella_9'})
        res = vote_consensus([es, es, prev])
        self.assertEqual(res.loc['A', 'Taxon'],
                         fam + 'g__Escherichia-Shigella')
        # A member vote resolves the composite to that member.
        sh = tax({'A': fam + 'g__Shigella'})
        res = vote_consensus([es, es, sh])
        self.assertEqual(res.loc['A', 'Taxon'], fam + 'g__Shigella')
        # 2 composite votes vs 2 Prevotella votes is a genuine tie.
        res = vote_consensus([es, es, prev, prev])
        self.assertEqual(res.loc['A', 'Taxon'], fam.rstrip('; '))

    def test_relaxed_keeps_every_strict_majority(self):
        # Whenever exact matching finds a strict (> 50 %) majority, relaxed
        # matching resolves at least as deep. (With min_majority=0.5 exact
        # mode can "win" 2-2 splits only because it separates names such as
        # Escherichia-Shigella / Escherichia; relaxed mode correctly sees a
        # tie there.)
        pool = ['g__Escherichia-Shigella', 'g__Escherichia', 'g__Shigella',
                'g__Burkholderia-Caballeronia-Paraburkholderia',
                'g__Burkholderia', 'g__Prevotella_9', 'g__Prevotella_A',
                'g__Veillonella', '']
        for n in range(1, 6):
            for combo in itertools.combinations_with_replacement(pool, n):
                lins = [('d__B', 'p__P', 'c__C', 'o__O', 'f__F', g, '')
                        for g in combo]
                for mm, strict in itertools.product((0.51, 0.67, 1.0),
                                                    (False, True)):
                    exact, _ = consensus_lineage(lins, mm, strict)
                    relaxed, _ = consensus_lineage(lins, mm, strict,
                                                   relaxed=True)
                    self.assertGreaterEqual(len(relaxed), len(exact), combo)

    def test_suffixes_above_genus(self):
        # GTDB/Greengenes2 suffixes appear at every rank. A Clostridia ASV
        # on which all three databases agree down to species must not be
        # truncated at Domain because the phylum names differ.
        silva = tax({'A': 'd__Bacteria; p__Firmicutes; c__Clostridia; '
                          'o__Lachnospirales; f__Lachnospiraceae; '
                          'g__Blautia; s__Blautia_obeum'})
        gtdb = tax({'A': 'd__Bacteria; p__Bacillota_A; c__Clostridia; '
                         'o__Lachnospirales; f__Lachnospiraceae; '
                         'g__Blautia_A; s__Blautia_A obeum'})
        gg2 = tax({'A': 'd__Bacteria; p__Firmicutes_A; '
                        'c__Clostridia_258483; o__Lachnospirales; '
                        'f__Lachnospiraceae; g__Blautia_A_141781; '
                        's__Blautia_A_141781 obeum'})
        full = ('d__Bacteria; p__Bacillota; c__Clostridia; '
                'o__Lachnospirales; f__Lachnospiraceae; g__Blautia; '
                's__Blautia obeum')
        for tables in ([silva, gtdb], [silva, gg2], [silva, gtdb, gg2]):
            res = vote_consensus(tables)
            self.assertEqual(res.loc['A', 'Taxon'], full)
            self.assertEqual(res.loc['A', 'Confidence'], 1.0)
        # By default every feature is written without suffixes ...
        res = vote_consensus([gtdb, gg2])
        self.assertEqual(res.loc['A', 'Taxon'], full)
        # ... keep_suffixes keeps the suffix shared by GTDB and GG2.
        res = vote_consensus([gtdb, gg2], keep_suffixes=True)
        self.assertEqual(res.loc['A', 'Taxon'],
                         'd__Bacteria; p__Bacillota_A; c__Clostridia; '
                         'o__Lachnospirales; f__Lachnospiraceae; '
                         'g__Blautia_A; s__Blautia_A obeum')
        # Exact mode keeps the conservative behaviour.
        res = vote_consensus([silva, gtdb], genus_matching='exact')
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria')

    def test_relaxed_does_not_merge_different_classes(self):
        # Bacillota (Bacilli) and Bacillota_A (Clostridia) share a phylum
        # key in relaxed mode, but still conflict at class.
        bac = tax({'A': 'd__Bacteria; p__Bacillota; c__Bacilli'})
        clo = tax({'A': 'd__Bacteria; p__Bacillota_A; c__Clostridia'})
        res = vote_consensus([bac, clo])
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__Bacillota')
        self.assertEqual(res.loc['A', 'Resolution'], 'Class-group')
        res = vote_consensus([bac, clo, clo])
        self.assertEqual(res.loc['A', 'Taxon'],
                         'd__Bacteria; p__Bacillota; c__Clostridia')
        # With suffixes, the phylum name comes only from the tables that
        # support the final lineage (not from the Bacilli table).
        res = vote_consensus([bac, clo, clo], keep_suffixes=True)
        self.assertEqual(res.loc['A', 'Taxon'],
                         'd__Bacteria; p__Bacillota_A; c__Clostridia')

    def test_resolution_and_alternatives(self):
        g = ('d__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; '
             'f__Streptococcaceae; g__Streptococcus; ')
        mitis = tax({'A': g + 's__Streptococcus_mitis'}, conf=[0.8])
        oralis = tax({'A': g + 's__Streptococcus oralis'}, conf=[0.8])
        genus = tax({'A': g.rstrip('; ')}, conf=[0.9])
        # Unresolvable species: the candidates are reported, not hidden.
        res = vote_consensus([mitis, oralis, genus])
        self.assertEqual(res.loc['A', 'Taxon'], g.rstrip('; '))
        self.assertEqual(res.loc['A', 'Resolution'], 'Species-group')
        self.assertEqual(res.loc['A', 'Alternatives'],
                         's__Streptococcus mitis [0.50] | '
                         's__Streptococcus oralis [0.50]')
        # A single candidate without enough support is still listed.
        res = vote_consensus([mitis, genus], min_votes=2)
        self.assertEqual(res.loc['A', 'Resolution'], 'Genus')
        self.assertEqual(res.loc['A', 'Alternatives'],
                         's__Streptococcus mitis [1.00]')
        # Complete lineage: minority species are listed as alternatives.
        res = vote_consensus([mitis, mitis, oralis],
                             species_delimiter='underscore')
        self.assertEqual(res.loc['A', 'Taxon'],
                         g + 's__Streptococcus_mitis')
        self.assertEqual(res.loc['A', 'Resolution'], 'Species')
        self.assertEqual(res.loc['A', 'Alternatives'],
                         's__Streptococcus_oralis [0.33]')
        # Unanimous: no alternatives.
        res = vote_consensus([mitis, mitis])
        self.assertEqual(res.loc['A', 'Alternatives'], '')
        res = vote_consensus([tax({'A': 'Unassigned'})])
        self.assertEqual(res.loc['A', 'Resolution'], 'Unassigned')

    def test_confidence_weighting(self):
        g = ('d__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; '
             'f__Streptococcaceae; g__Streptococcus; ')
        strong = tax({'A': g + 's__Streptococcus mitis'}, conf=[0.95])
        weak = tax({'A': g + 's__Streptococcus oralis'}, conf=[0.55])
        res = vote_consensus([strong, weak])
        self.assertEqual(res.loc['A', 'Taxon'], g + 's__Streptococcus mitis')
        self.assertAlmostEqual(res.loc['A', 'Confidence'], 0.95 / 1.5,
                               places=4)
        # min_votes still counts tables, not weight.
        res = vote_consensus([strong, weak], min_votes=2)
        self.assertEqual(res.loc['A', 'Taxon'], g.rstrip('; '))
        res = vote_consensus([strong, weak], vote_weighting='equal')
        self.assertEqual(res.loc['A', 'Taxon'], g.rstrip('; '))
        self.assertEqual(res.loc['A', 'Resolution'], 'Species-group')

    def test_composite_above_genus(self):
        base = 'd__Bacteria; p__Bacillota; c__Clostridia; '
        silva = tax({'A': base + 'o__Peptostreptococcales-Tissierellales'})
        gtdb = tax({'A': base + 'o__Tissierellales'})
        res = vote_consensus([silva, gtdb])
        self.assertEqual(res.loc['A', 'Taxon'], base + 'o__Tissierellales')

    def test_bracketed_silva_groups(self):
        fam = ('d__Bacteria; p__Bacillota; c__Clostridia; '
               'o__Lachnospirales; f__Lachnospiraceae; ')
        silva_sp = tax({'A': fam + 'g__[Ruminococcus]_gnavus_group; '
                                   's__[Ruminococcus]_gnavus'})
        silva_g = tax({'A': fam + 'g__[Ruminococcus]_gnavus_group'})
        gtdb = tax({'A': fam + 'g__Mediterraneibacter_A; '
                               's__Mediterraneibacter_A gnavus'})
        # Species-level evidence transfers genus and species by default.
        res = vote_consensus([silva_sp, gtdb])
        self.assertEqual(res.loc['A', 'Taxon'],
                         fam + 'g__Mediterraneibacter; '
                               's__Mediterraneibacter gnavus')
        # Genus-only SILVA group needs the opt-in group map.
        res = vote_consensus([silva_g, gtdb], min_majority=0.6)
        self.assertEqual(res.loc['A', 'Taxon'], fam.rstrip('; '))
        res = vote_consensus([silva_g, gtdb], min_majority=0.6,
                             use_silva_group_synonyms=True)
        # Species comes from GTDB alone (SILVA abstains) and is written
        # with the reported genus name.
        self.assertEqual(res.loc['A', 'Taxon'],
                         fam + 'g__Mediterraneibacter; '
                               's__Mediterraneibacter gnavus')
        res = vote_consensus([silva_g, gtdb], min_majority=0.6, min_votes=2,
                             use_silva_group_synonyms=True)
        self.assertEqual(res.loc['A', 'Taxon'], fam + 'g__Mediterraneibacter')

    def test_strict_vs_ignore_missing(self):
        t1 = tax({'A': STREP})
        t2 = tax({'A': 'd__Bacteria; p__Bacillota'})
        res = vote_consensus([t1, t2], unclassified_handling='strict')
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__Bacillota')
        res = vote_consensus([t1, t2])
        self.assertEqual(res.loc['A', 'Taxon'], STREP)

    def test_missing_features(self):
        t1 = tax({'A': STREP, 'B': STREP})
        t2 = tax({'A': STREP})
        res = vote_consensus([t1, t2])
        self.assertEqual(list(res.index), ['A', 'B'])
        self.assertEqual(res.loc['B', 'Taxon'], STREP)
        res = vote_consensus([t1, t2], unclassified_handling='strict',
                             min_majority=0.6)
        self.assertEqual(res.loc['B', 'Taxon'], 'Unassigned')
        self.assertEqual(res.loc['B', 'Confidence'], 0.0)

    def test_min_confidence_filters_inputs(self):
        t1 = tax({'A': STREP}, conf=[0.95])
        t2 = tax({'A': 'd__Bacteria; p__Pseudomonadota'}, conf=[0.4])
        res = vote_consensus([t1, t2], min_confidence=0.7)
        self.assertEqual(res.loc['A', 'Taxon'], STREP)
        # Unfiltered, the 0.95 vote outweighs the 0.4 vote ...
        res = vote_consensus([t1, t2], min_confidence=0.0)
        self.assertEqual(res.loc['A', 'Taxon'], STREP)
        # ... but with one vote per table they tie at phylum.
        res = vote_consensus([t1, t2], min_confidence=0.0,
                             vote_weighting='equal')
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria')
        # Confidence -1 ("not computed") is never filtered and weighs 1.
        t3 = tax({'A': 'd__Bacteria; p__Pseudomonadota'}, conf=[-1.0])
        res = vote_consensus([t1, t3], min_confidence=0.7)
        self.assertEqual(res.loc['A', 'Taxon'],
                         'd__Bacteria; p__Pseudomonadota')
        res = vote_consensus([t1, t3], min_confidence=0.7,
                             vote_weighting='equal')
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria')

    def test_all_unassigned_and_empty(self):
        res = vote_consensus([tax({'A': 'Unassigned'}),
                              tax({'A': 'Unassigned'})])
        self.assertEqual(res.loc['A', 'Taxon'], 'Unassigned')
        empty = tax({})
        res = vote_consensus([empty, empty])
        self.assertEqual(len(res), 0)
        self.assertEqual(list(res.columns),
                         ['Taxon', 'Confidence', 'Resolution',
                          'Alternatives'])

    def test_feature_id_column_accepted(self):
        df = pd.DataFrame({'Feature ID': ['A'], 'Taxon': [STREP]})
        res = vote_consensus([df, df])
        self.assertEqual(res.loc['A', 'Taxon'], STREP)

    def test_validation(self):
        t = tax({'A': STREP})
        with self.assertRaises(ValueError):
            vote_consensus([])
        with self.assertRaises(ValueError):
            vote_consensus([t], min_majority=0.3)
        with self.assertRaises(ValueError):
            vote_consensus([t], unclassified_handling='lenient')
        with self.assertRaises(ValueError):
            vote_consensus([t], species_delimiter='dash')
        with self.assertRaises(ValueError):
            vote_consensus([t], genus_matching='fuzzy')
        with self.assertRaises(FileNotFoundError):
            vote_consensus([t], synonyms_file='/no/such/file.tsv')
        dup = pd.DataFrame({'Taxon': [STREP, STREP]},
                           index=pd.Index(['A', 'A'], name='Feature ID'))
        with self.assertRaises(ValueError):
            vote_consensus([dup])

    def test_parallel_matches_serial(self):
        import q2_consensus_taxonomy._consensus as mod
        ids = [f'F{i}' for i in range(300)]
        alt = 'd__Bacteria; p__Bacillota; c__Clostridia'
        t1 = tax({i: STREP for i in ids})
        t2 = tax({i: (STREP if n % 3 else alt) for n, i in enumerate(ids)})
        t3 = tax({i: (alt if n % 2 else STREP) for n, i in enumerate(ids)})
        serial = vote_consensus([t1, t2, t3], n_jobs=1)
        old = mod._MIN_FEATURES_FOR_PARALLEL
        mod._MIN_FEATURES_FOR_PARALLEL = 1
        try:
            parallel = vote_consensus([t1, t2, t3], n_jobs=2)
        finally:
            mod._MIN_FEATURES_FOR_PARALLEL = old
        pd.testing.assert_frame_equal(serial, parallel)


if __name__ == '__main__':
    unittest.main()
