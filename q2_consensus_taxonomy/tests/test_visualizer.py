import os
import tempfile
import unittest

import pandas as pd

from q2_consensus_taxonomy._visualizer import _depth, summarize_consensus


class TestVisualizer(unittest.TestCase):

    def test_depth(self):
        self.assertEqual(_depth('Unassigned'), 0)
        self.assertEqual(_depth('d__Bacteria; p__Bacillota'), 2)
        # Other formats are measured too (previously reported as 0).
        self.assertEqual(_depth('D_0__Bacteria;D_1__Firmicutes'), 2)
        self.assertEqual(_depth('k__Bacteria; p__Firmicutes; c__'), 2)

    def test_summarize_escapes_and_writes(self):
        df = pd.DataFrame(
            {'Taxon': ['d__Bacteria; p__Bacillota', 'Unassigned',
                       'd__Bacteria; p__</script><b>x'],
             'Confidence': [1.0, 0.0, 0.5]},
            index=pd.Index(['ASV1', 'ASV2', 'ASV3'], name='Feature ID'))
        with tempfile.TemporaryDirectory() as d:
            summarize_consensus(d, df)
            with open(os.path.join(d, 'index.html'), encoding='utf-8') as f:
                page = f.read()
            self.assertTrue(
                os.path.exists(os.path.join(d, 'consensus_taxonomy.tsv')))
        self.assertIn('Consensus Taxonomy Summary', page)
        self.assertIn('ASV1', page)
        self.assertNotIn('</script><b>', page)
        self.assertEqual(page.count('</script>'), 3)

    def test_without_confidence_column(self):
        df = pd.DataFrame({'Taxon': ['d__Bacteria']},
                          index=pd.Index(['A'], name='Feature ID'))
        with tempfile.TemporaryDirectory() as d:
            summarize_consensus(d, df)

    def _render(self, df):
        with tempfile.TemporaryDirectory() as d:
            summarize_consensus(d, df)
            with open(os.path.join(d, 'index.html'), encoding='utf-8') as f:
                page = f.read()
            tsv = pd.read_csv(os.path.join(d, 'consensus_taxonomy.tsv'),
                              sep='\t', index_col=0, dtype=str,
                              keep_default_na=False)
        return page, tsv

    def test_resolution_and_alternatives(self):
        df = pd.DataFrame(
            {'Taxon': ['d__Bacteria; p__Bacillota; c__Clostridia',
                       'd__Bacteria; p__Bacillota', 'Unassigned'],
             'Confidence': [1.0, 0.6, 0.0],
             'Resolution': ['Class', 'Class-group', 'Unassigned'],
             'Alternatives': ['', 'c__Bacilli [0.40] | c__<b>x [0.20]', '']},
            index=pd.Index(['A', 'B', 'C'], name='Feature ID'))
        page, tsv = self._render(df)
        resolution = page.split('<h2>Resolution</h2>')[1].split('</table>')[0]
        # Deepest rank first, groups after their rank, Unassigned last.
        self.assertLess(resolution.index('<td>Class</td>'),
                        resolution.index('<td>Class-group</td>'))
        self.assertLess(resolution.index('<td>Class-group</td>'),
                        resolution.index('<td>Unassigned</td>'))
        self.assertIn('33.3%', resolution)
        # One feature has alternatives; the card shows the count.
        card = page.split('Features with alternative candidates')[1]
        self.assertIn('<div class="metric">1</div>', card)
        # Alternatives are in the JSON payload, escaped, and in the TSV.
        self.assertNotIn('c__<b>x', page)
        self.assertIn('c__Bacilli [0.40]', page)
        self.assertEqual(tsv.loc['B', 'Resolution'], 'Class-group')
        self.assertEqual(tsv.loc['B', 'Alternatives'],
                         'c__Bacilli [0.40] | c__<b>x [0.20]')

    def test_without_resolution_columns(self):
        # Taxonomies not produced by vote-consensus 0.3+ still render.
        df = pd.DataFrame({'Taxon': ['d__Bacteria'], 'Confidence': [0.9]},
                          index=pd.Index(['A'], name='Feature ID'))
        page, tsv = self._render(df)
        self.assertIn('No "Resolution" column', page)
        card = page.split('Features with alternative candidates')[1]
        self.assertIn('<div class="metric">0</div>', card)

    def test_missing_resolution_values(self):
        df = pd.DataFrame(
            {'Taxon': ['d__Bacteria', 'd__Bacteria'],
             'Resolution': ['Domain', None],
             'Alternatives': [None, None]},
            index=pd.Index(['A', 'B'], name='Feature ID'))
        page, _ = self._render(df)
        resolution = page.split('<h2>Resolution</h2>')[1].split('</table>')[0]
        self.assertIn('<td>Domain</td>', resolution)
        self.assertNotIn('nan', resolution)
        self.assertNotIn('None', resolution)


if __name__ == '__main__':
    unittest.main()
