import unittest

try:
    from q2_consensus_taxonomy.plugin_setup import plugin
except ImportError:  # QIIME 2 not installed
    plugin = None


@unittest.skipIf(plugin is None, 'QIIME 2 is not installed.')
class TestPluginSetup(unittest.TestCase):

    def test_registration(self):
        self.assertEqual(plugin.name, 'consensus-taxonomy')
        self.assertIn('vote_consensus', plugin.methods)
        self.assertIn('summarize_consensus', plugin.visualizers)

    def test_artifact_round_trip(self):
        import pandas as pd
        from qiime2 import Artifact
        df1 = pd.DataFrame(
            {'Taxon': ['d__Bacteria; p__Firmicutes', 'Unassigned'],
             'Confidence': ['0.99', '0.5']},
            index=pd.Index(['A', 'B'], name='Feature ID'))
        df2 = pd.DataFrame(
            {'Taxon': ['d__Bacteria; p__Bacillota', 'Unassigned'],
             'Confidence': ['0.9', '0.5']},
            index=pd.Index(['A', 'B'], name='Feature ID'))
        arts = [Artifact.import_data('FeatureData[Taxonomy]', d)
                for d in (df1, df2)]
        action = plugin.actions['vote_consensus']
        out, = action(taxonomies=arts)
        res = out.view(pd.DataFrame)
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__Bacillota')
        viz, = plugin.actions['summarize_consensus'](taxonomy=out)

    def test_synonyms_metadata(self):
        import pandas as pd
        from qiime2 import Artifact, Metadata
        df1 = pd.DataFrame({'Taxon': ['d__Bacteria; p__Foo']},
                           index=pd.Index(['A'], name='Feature ID'))
        df2 = pd.DataFrame({'Taxon': ['d__Bacteria; p__Bar']},
                           index=pd.Index(['A'], name='Feature ID'))
        arts = [Artifact.import_data('FeatureData[Taxonomy]', d)
                for d in (df1, df2)]
        md = Metadata(pd.DataFrame(
            {'accepted_name': ['p__Bar']},
            index=pd.Index(['p__Foo'], name='id')))
        out, = plugin.actions['vote_consensus'](taxonomies=arts,
                                                synonyms=md)
        res = out.view(pd.DataFrame)
        self.assertEqual(res.loc['A', 'Taxon'], 'd__Bacteria; p__Bar')


if __name__ == '__main__':
    unittest.main()
