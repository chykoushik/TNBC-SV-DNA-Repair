import unittest

import numpy as np
import pandas as pd

from src.phase2a_benchmark import score_matrix, loss
from src.phase2a_validate import fractional_details
from src.population_sv import overlap, vcf_description
from src.scanb_wgs import FLAGS, annotate_brca
from src.stage3_single_cell import signed_rank_p


class AnalysisTests(unittest.TestCase):
    def test_held_out_values_use_only_training_reference(self):
        train = pd.DataFrame({'gene1':[1.,3.], 'gene2':[0.,4.]})
        test = pd.DataFrame({'gene1':[4.,400.], 'gene2':[4.,400.]})
        result = score_matrix(train,test,{'score':('gene1','gene2')})
        self.assertEqual(result.score.iloc[0],1.5)
        self.assertEqual(result.score.iloc[0],score_matrix(train,test.iloc[:1],{'score':('gene1','gene2')}).score.iloc[0])

    def test_fractional_loss_supports_exact_endpoints(self):
        result=loss([0,1],[.25,.75],True)
        np.testing.assert_allclose(result,[-2*np.log(.75)]*2)

    def test_fractional_ame_matches_finite_difference(self):
        from scipy.special import expit
        data=pd.DataFrame({
            'candidate_mean_z':np.linspace(-2,2,50),
            'proliferation_mean_z':np.sin(np.linspace(-2,2,50)),
            'previous_proliferation_mean_z':np.cos(np.linspace(-2,2,50)),
        })
        x=data.candidate_mean_z
        data['HRDetect_probability']=expit(.1+.5*x+.07*np.cos(3*x))
        r=fractional_details(data).iloc[0]
        import statsmodels.api as sm
        fit=sm.GLM(data.HRDetect_probability,sm.add_constant(x),family=sm.families.Binomial()).fit()
        eta=fit.params.iloc[0]+fit.params.iloc[1]*x
        epsilon=1e-6
        numerical=((expit(eta+epsilon*fit.params.iloc[1])-expit(eta-epsilon*fit.params.iloc[1]))/(2*epsilon)).mean()
        self.assertAlmostEqual(r.ame,numerical,places=8)
        self.assertGreater(r.ame_se,0)

    def test_half_open_and_insertion_breakpoint(self):
        self.assertFalse(overlap(0,10,10,20))
        self.assertTrue(overlap(9,11,10,20))
        self.assertEqual(vcf_description('1',10,'A','ATTT','INS',3),[('1',10,11)])
        self.assertEqual(vcf_description('1',10,'ATTT','A','DEL',-3),[('1',10,13)])
        self.assertEqual(vcf_description('1',10,'A','N[2:500[','BND',0),[])
        self.assertEqual(overlap(pd.Series([0,9]),pd.Series([10,11]),10,20).tolist(),[False,True])

    def test_explicit_signed_rank_handles_zeros_and_ties(self):
        self.assertEqual(signed_rank_p([0,1,1,2],17),(.25,'exact_sign_permutation'))
        self.assertEqual(signed_rank_p([0,0,0],17),(1.,'all_zero'))
        self.assertEqual(signed_rank_p([0,-1,-1,-2],11),(.25,'exact_sign_permutation'))

    def test_brca_unknown_is_not_negative(self):
        source=pd.DataFrame([[0,0,0,0],[0,np.nan,0,0],[0,np.nan,1,0]],columns=FLAGS)
        results=annotate_brca(source)
        self.assertEqual(results.brca_status.tolist(),
                         ['no_reported_genetic_alteration','unknown','documented_altered'])
        self.assertTrue(pd.isna(results.biallelic.iloc[1]))
