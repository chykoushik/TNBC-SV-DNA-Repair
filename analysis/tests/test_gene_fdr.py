import unittest
from pathlib import Path
import tempfile

import pandas as pd
import numpy as np
from src.gene_fdr import annotate_tcga_gene_results, correction_table, export_tcga
from scripts.build_computational_release import verify_excel
from src.statistics import bh


class GeneFDRTests(unittest.TestCase):
    def test_bh_restores_order_and_handles_ties_and_missing_values(self):
        raw = np.array([.04, np.nan, .01, .01, .8])
        adjusted = bh(raw)
        np.testing.assert_allclose(adjusted, [.04*4/3, np.nan, .02, .02, .8])
        self.assertTrue(np.all(adjusted[np.isfinite(raw)] >= raw[np.isfinite(raw)]))

    def test_families_and_covariance_are_independent(self):
        def row(gene, p, robust, q):
            return dict(gene=gene, model='OLS', outcome='HRD', N=30, status='estimated',
                        beta=.1, p=p, hc3_p=robust, hc3_ci_low=-.2, hc3_ci_high=.4, fdr=q)
        table = correction_table({
            'candidate': [row('A', .01, .2, .02), row('B', .4, .02, .4)],
            'comparator': [row('C', .02, .03, .02)],
        })
        self.assertEqual(table.gene.tolist(), ['A', 'B', 'C'])
        self.assertEqual(table.family_size.tolist(), [2, 2, 1])
        np.testing.assert_allclose(table.hc3_bh, [.2, .04, .03])

    def test_source_annotation_and_export_keep_covariance_pairs(self):
        def row(gene, model, p, robust):
            return dict(gene=gene, model=model, outcome='HRD_total', N=103,
                        status='estimated', beta=.1, p=p, hc3_p=robust,
                        hc3_ci_low=-.2, hc3_ci_high=.4)
        candidate = [row('A','Exploratory single candidate',.04,.3),
                     row('B','Exploratory single candidate',.2,.01),
                     row('C','Exploratory single candidate',.6,np.nan)]
        canonical = [row('X','Canonical single gene',.5,.2),
                     row('X','Candidate beyond canonical X',.4,.05)]
        annotate_tcga_gene_results(candidate, canonical)
        np.testing.assert_allclose([r['fdr'] for r in candidate], [.3,.02,np.nan])
        np.testing.assert_allclose([r['conventional_bh'] for r in candidate], [.12,.3,.6])
        self.assertEqual(canonical[0]['fdr'], .2)
        self.assertEqual(canonical[1]['fdr'], .05)
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)
            previous = export_tcga(path, candidate[::-1], canonical, excel=True)
            csv_path = path/'bh_candidate_single.csv'
            verify_excel(csv_path)
            exported = pd.read_csv(csv_path).set_index('gene')
            self.assertEqual(exported.loc['B','reporting_bh_hc3'], .02)
            self.assertEqual(exported.loc['B','reporting_p_hc3'], .01)
            self.assertTrue(pd.isna(exported.loc['C','reporting_bh_hc3']))
            self.assertEqual(exported.loc['B','family_size'],3)
            with self.assertRaises(FileExistsError):
                export_tcga(path,candidate,canonical)
            current = correction_table({'candidate_single':candidate}).set_index('gene')
            prior = previous[previous.family=='candidate_single'].set_index('gene')
            pd.testing.assert_series_equal(current.hc3_bh,prior.hc3_bh.reindex(current.index))
