import json
import os
import tempfile
import unittest

from q2_consensus_taxonomy._taxonomy import (
    TaxonomyParser, canonical_species, load_synonyms,
)


class TestCanonicalSpecies(unittest.TestCase):
    def test_formats(self):
        self.assertEqual(canonical_species('Cutibacterium_acnes'),
                         'Cutibacterium acnes')
        self.assertEqual(canonical_species('Cutibacterium acnes'),
                         'Cutibacterium acnes')
        # GTDB placeholder suffix must survive.
        self.assertEqual(canonical_species('Streptococcus_A mitis'),
                         'Streptococcus_A mitis')
        # Greengenes 13_8 epithet-only species.
        self.assertEqual(canonical_species('mitis', genus='Streptococcus'),
                         'Streptococcus mitis')

    def test_uninformative(self):
        for name in ('uncultured_bacterium', 'Streptococcus_sp.',
                     'human_gut_metagenome', 'unidentified', ''):
            self.assertEqual(canonical_species(name), '', name)


class TestParser(unittest.TestCase):
    def setUp(self):
        self.p = TaxonomyParser(load_synonyms())

    def test_species_transfer_moves_genus(self):
        lin = self.p.parse(
            'd__Bacteria; p__Actinobacteria; c__Actinomycetes; '
            'o__Propionibacteriales; f__Propionibacteriaceae; '
            'g__Propionibacterium; s__Propionibacterium acnes')
        self.assertEqual(lin[1], 'p__Actinomycetota')
        self.assertEqual(lin[5], 'g__Cutibacterium')
        self.assertEqual(lin[6], 's__Cutibacterium acnes')

    def test_genus_not_blindly_renamed(self):
        # Propionibacterium is still a valid genus.
        lin = self.p.parse('d__Bacteria; g__Propionibacterium; '
                           's__Propionibacterium freudenreichii')
        self.assertEqual(lin[5], 'g__Propionibacterium')
        self.assertEqual(lin[6], 's__Propionibacterium freudenreichii')
        # Lactobacillus is still a valid genus.
        lin = self.p.parse('d__Bacteria; g__Lactobacillus')
        self.assertEqual(lin[5], 'g__Lactobacillus')

    def test_underscore_species_synonym(self):
        lin = self.p.parse('d__Bacteria; g__Propionibacterium; '
                           's__Propionibacterium_acnes')
        self.assertEqual(lin[6], 's__Cutibacterium acnes')
        self.assertEqual(lin[5], 'g__Cutibacterium')

    def test_greengenes_13_8(self):
        lin = self.p.parse('k__Bacteria; p__Firmicutes; c__Bacilli; '
                           'o__Lactobacillales; f__Streptococcaceae; '
                           'g__Streptococcus; s__mitis')
        self.assertEqual(lin[0], 'd__Bacteria')
        self.assertEqual(lin[1], 'p__Bacillota')
        self.assertEqual(lin[6], 's__Streptococcus mitis')

    def test_silva_132_prefixes(self):
        lin = self.p.parse('D_0__Bacteria;D_1__Firmicutes;D_2__Bacilli')
        self.assertEqual(lin[:3], ('d__Bacteria', 'p__Bacillota',
                                   'c__Bacilli'))

    def test_prefixless_positional(self):
        lin = self.p.parse('Bacteria;Proteobacteria;Gammaproteobacteria')
        self.assertEqual(lin[:3], ('d__Bacteria', 'p__Pseudomonadota',
                                   'c__Gammaproteobacteria'))

    def test_bare_epithet_without_genus_is_unresolved(self):
        lin = self.p.parse('d__Bacteria; g__; s__mitis')
        self.assertEqual(lin[5:], ('', ''))

    def test_species_implies_genus(self):
        lin = self.p.parse('d__Bacteria; p__Firmicutes; g__; '
                           's__Streptococcus mitis')
        self.assertEqual(lin[5], 'g__Streptococcus')
        # 'Candidatus' is not a genus.
        lin = self.p.parse('d__Bacteria; s__Candidatus Saccharimonas '
                           'aalborgensis')
        self.assertEqual(lin[5], '')

    def test_relaxed_keys(self):
        from q2_consensus_taxonomy._taxonomy import genus_keys, species_key
        self.assertEqual(genus_keys('g__Escherichia-Shigella'),
                         {'g__Escherichia', 'g__Shigella'})
        for g in ('g__Prevotella_9', 'g__Prevotella_A',
                  'g__Clostridium_sensu_stricto_1'):
            self.assertEqual(len(genus_keys(g)), 1)
        self.assertEqual(genus_keys('g__Clostridium_sensu_stricto_1'),
                         {'g__Clostridium'})
        # Placeholder clusters and bracketed groups are left untouched.
        for g in ('g__Lachnospiraceae_NK4A136_group',
                  'g__Ruminococcaceae_UCG-014',
                  'g__[Ruminococcus]_torques_group'):
            self.assertEqual(genus_keys(g), {g})
        self.assertEqual(species_key('s__Prevotella_A copri'),
                         's__Prevotella copri')

    def test_suffixes_all_ranks(self):
        from q2_consensus_taxonomy._taxonomy import (
            name_root, species_key, taxon_keys)
        cases = {
            'Bacillota_A': 'Bacillota', 'Bacillota_I': 'Bacillota',
            'Clostridia_258483': 'Clostridia',
            'Blautia_A_141781': 'Blautia', 'CAG-74_123456': 'CAG-74',
            # Left untouched:
            'Family_XIII': 'Family_XIII', 'UCG-002': 'UCG-002',
            'Candidatus_Saccharimonas': 'Candidatus_Saccharimonas',
        }
        for name, root in cases.items():
            self.assertEqual(name_root(name), root, name)
        self.assertEqual(taxon_keys('p__Bacillota_A'), {'p__Bacillota'})
        self.assertEqual(taxon_keys('o__Peptostreptococcales-Tissierellales'),
                         {'o__Peptostreptococcales', 'o__Tissierellales'})
        self.assertEqual(species_key('s__Blautia_A_141781 obeum'),
                         's__Blautia obeum')

    def test_synonym_keeps_suffix(self):
        p = TaxonomyParser(load_synonyms())
        self.assertEqual(p.parse('d__Bacteria; p__Firmicutes_A')[1],
                         'p__Bacillota_A')
        self.assertEqual(p.parse('d__Bacteria; p__Firmicutes')[1],
                         'p__Bacillota')

    def test_placeholders_and_unassigned(self):
        lin = self.p.parse('d__Bacteria; p__Bacillota; c__uncultured; '
                           'o__; f__unidentified')
        self.assertEqual(lin, ('d__Bacteria', 'p__Bacillota', '', '', '',
                               '', ''))
        for label in ('Unassigned', 'Unclassified', '', None):
            self.assertEqual(self.p.parse(label), ('',) * 7)


class TestSynonymFiles(unittest.TestCase):
    def test_tsv_and_chain(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'syn.tsv')
            with open(path, 'w') as fh:
                fh.write('old\tnew\n'
                         'g__Foo\tg__Bar\n'
                         'g__Bar\tg__Baz\n')
            syn = load_synonyms(path)
        self.assertEqual(syn['g__Foo'], 'g__Baz')
        self.assertEqual(syn['p__Firmicutes'], 'p__Bacillota')
        p = TaxonomyParser(syn)
        lin = p.parse('d__Bacteria; g__Foo; s__Foo bar')
        self.assertEqual(lin[5], 'g__Baz')
        self.assertEqual(lin[6], 's__Baz bar')

    def test_json_without_builtin(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'syn.json')
            with open(path, 'w') as fh:
                json.dump({'s__Foo_bar': 's__Qux_bar'}, fh)
            syn = load_synonyms(path, use_builtin=False)
        self.assertEqual(syn, {'s__Foo bar': 's__Qux bar'})

    def test_bom_and_extra_pairs(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'syn.tsv')
            with open(path, 'w', encoding='utf-8-sig') as fh:
                fh.write('g__Foo\tg__Bar\n')
            syn = load_synonyms(path, use_builtin=False,
                                extra_pairs=[('g__Foo', 'g__Qux')])
        # Metadata pairs take precedence over the file.
        self.assertEqual(syn, {'g__Foo': 'g__Qux'})

    def test_errors(self):
        with self.assertRaises(FileNotFoundError):
            load_synonyms('/nonexistent/synonyms.tsv')
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'bad.json')
            with open(path, 'w') as fh:
                json.dump({'g__Foo': 'f__Bar'}, fh)
            with self.assertRaisesRegex(ValueError, 'same rank'):
                load_synonyms(path)
            with open(path, 'w') as fh:
                json.dump({'g__A': 'g__B', 'g__B': 'g__A'}, fh)
            with self.assertRaisesRegex(ValueError, 'Circular'):
                load_synonyms(path, use_builtin=False)


if __name__ == '__main__':
    unittest.main()
