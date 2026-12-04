"""Computational comparisons and validation for a completed isolated reproduction."""
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import norm
import statsmodels.api as sm

from .phase2a_benchmark import NINE, SEED, compare, fit, loss
from .covariates import PROLIFERATION_GENES
from .stage4_scanb import STAGE4_PROLIFERATION


def reproduce_comparison(project, reference):
    specs = [
        ('stage2', 'primary_hrd_model.csv', 'tcga', ['outcome','model','predictor']),
        ('stage2', 'proliferation_analysis.csv', 'tcga', ['outcome','model','predictor']),
        ('stage2', 'adjusted_models.csv', 'tcga', ['outcome','model','predictor']),
        ('stage2', 'secondary_outcomes.csv', 'tcga', ['outcome','model','predictor']),
        ('stage2', 'single_gene_results.csv', 'tcga', ['gene','outcome','model']),
        ('stage2', 'canonical_comparison.csv', 'tcga', ['gene','outcome','model']),
        ('stage4', 'scanb_primary_results.csv', 'scanb', ['outcome','model','predictor']),
        ('stage4', 'scanb_adjusted_results.csv', 'scanb', ['outcome','model','predictor']),
        ('stage3', 'metabric_results.csv', 'metabric', ['component','endpoint','gene','model']),
    ]
    fields = ('N','beta','p','ci_low','ci_high','hc3_se','hc3_p','hc3_ci_low','hc3_ci_high',
              'spearman_rho','r_squared','fdr','primary_hc3_holm_p','hazard_ratio')
    comparisons = []
    for stage, filename, folder, keys in specs:
        old = pd.read_csv(project/'outputs/v2'/stage/filename)
        new = pd.read_csv(reference/'tables'/folder/filename)
        paired = old.merge(new, on=keys, suffixes=('_original','_regenerated'),
                           how='outer', indicator=True, validate='one_to_one')
        for row in paired.to_dict('records'):
            for field in fields:
                old_key, new_key = f'{field}_original', f'{field}_regenerated'
                if old_key not in row or new_key not in row:
                    continue
                a, b = row[old_key], row[new_key]
                comparisons.append(dict(cohort=folder, output=filename, **{key:row[key] for key in keys},
                                        metric=field, original=a, regenerated=b,
                                        matched=row['_merge']=='both' and bool(np.isclose(a,b,atol=1e-12,rtol=1e-9,equal_nan=True))))
    return pd.DataFrame(comparisons)


def fractional_details(scanb):
    columns = ['HRDetect_probability','candidate_mean_z','proliferation_mean_z',
               'previous_proliferation_mean_z']
    complete = scanb[columns].dropna()
    source = complete.HRDetect_probability
    ols = fit(source, complete[['candidate_mean_z']], False)
    cook = ols.get_influence().cooks_distance[0]
    outputs = []
    for subset, data in [('all_complete', complete), ('exclude_OLS_Cook_gt_4_over_n', complete.iloc[cook <= 4/len(complete)])]:
        y = data.HRDetect_probability
        for label, covariates in [('unadjusted', []), ('primary_panel', ['proliferation_mean_z']),
                                  ('alternative_panel', ['previous_proliferation_mean_z'])]:
            predictors = ['candidate_mean_z', *covariates]
            model = fit(y, data[predictors], True)
            x = model.model.exog
            probabilities = np.asarray(model.fittedvalues)
            slope = probabilities * (1-probabilities)
            beta = model.params['candidate_mean_z']
            gradient = beta*np.mean(x*(slope*(1-2*probabilities))[:,None], axis=0)
            gradient[model.params.index.get_loc('candidate_mean_z')] += slope.mean()
            ame = beta*slope.mean()
            ame_se = np.sqrt(gradient @ model.cov_params().to_numpy() @ gradient)
            ci = model.conf_int().loc['candidate_mean_z']
            outputs.append(dict(subset=subset, model=label, N=len(y), beta=beta,
                                robust_se=model.bse['candidate_mean_z'], ci_low=ci.iloc[0], ci_high=ci.iloc[1],
                                p=model.pvalues['candidate_mean_z'], covariance='HC0', converged=model.converged,
                                y_min=y.min(), y_max=y.max(), zeros=int((y==0).sum()), ones=int((y==1).sum()),
                                fitted_min=probabilities.min(), fitted_max=probabilities.max(),
                                ame=ame, ame_se=ame_se, ame_ci_low=ame-norm.ppf(.975)*ame_se,
                                ame_ci_high=ame+norm.ppf(.975)*ame_se))
    return pd.DataFrame(outputs)


def incremental(models, predictions):
    rng = np.random.default_rng(SEED)
    output = []
    for keys, group in models.groupby(['cohort','endpoint','panel','scope'], sort=False):
        cohort, endpoint, panel, scope = keys
        perf = group.set_index('model')
        prediction = predictions[
            (predictions.cohort==cohort)&(predictions.endpoint==endpoint)&
            (predictions.panel==panel)&(predictions.scope==scope)]
        by_id = prediction.pivot(index='sample_id', columns='model', values='predicted')
        truth = prediction.drop_duplicates('sample_id').set_index('sample_id').observed.loc[by_id.index]
        comparisons = [('proliferation','nine_plus_proliferation'),
                       ('HORMAD1','nine'), ('eight','nine'),
                       ('HORMAD1_plus_proliferation','nine_plus_proliferation'),
                       ('HORMAD1','HORMAD1_plus_eight'),
                       ('HORMAD1_plus_proliferation','HORMAD1_plus_eight_proliferation')]
        if scope=='covariate_matched':
            comparisons.append(('proliferation_plus_covariates','nine_plus_proliferation_covariates'))
        bounded = endpoint == 'HRDetect_probability'
        draws = rng.integers(len(truth), size=(2000,len(truth)))
        for reduced, full in comparisons:
            delta = loss(truth, by_id[reduced], bounded)-loss(truth, by_id[full], bounded)
            lo, hi = np.quantile(delta[draws].mean(axis=1), [.025,.975])
            output.append(dict(cohort=cohort, endpoint=endpoint, panel=panel, scope=scope, n=len(truth),
                               baseline=reduced, comparison=full,
                               delta_r_squared=perf.loc[full,'r_squared']-perf.loc[reduced,'r_squared'],
                               improvement_in_sample_loss=perf.loc[reduced,'in_sample_loss']-perf.loc[full,'in_sample_loss'],
                               improvement_held_out_loss=delta.mean(), conditional_ci_low=lo, conditional_ci_high=hi,
                               interval='paired resampling of fixed held-out predictions; excludes refitting variability'))
    return pd.DataFrame(output)


def schematic(dest, tcga_n, scanb_n, metabric_n):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams['svg.fonttype'] = 'none'
    figure, ax = plt.subplots(figsize=(13, 7.2))
    ax.set(xlim=(0, 12), ylim=(0, 7))
    ax.axis('off')

    def box(x, y, title, body, color):
        ax.text(x,y,title+'\n'+body,va='center',ha='center',fontsize=10,linespacing=1.6,
                bbox={'boxstyle':'round,pad=.7','facecolor':color,'edgecolor':'#34495e'})

    ax.text(6,6.7,'TNBC expression and genomic instability study design',
            fontsize=17, weight='bold', ha='center')
    box(6,5.65,'Predefined nine-gene score',
        'HORMAD1, HORMAD2, STAG3, REC8, SMC1B, SYCP2, SYCP3, MSH4, MSH5\nEqual mean of gene z-scores within each cohort','#eff2f6')
    for x, title, body, color in [
        (1.8,'A   TCGA-BRCA primary',f'{tcga_n} tumors / total HRD\nOLS with HC3\nProliferation adjustment','#e1eef8'),
        (6,'B   SCAN-B external',f'{scanb_n} tumors / HRDetect, scarHRD\nOLS and fractional logit\nProliferation adjustment','#def1ea'),
        (10.2,'C   METABRIC proxy',f'{metabric_n} tumors / altered-gene fraction\nOLS with HC3\nAge and proliferation adjustment','#f5ebd9'),
    ]:
        ax.annotate('',xy=(x,4.3),xytext=(6,5.11),arrowprops={'arrowstyle':'->','color':'#536777'})
        box(x,3.58,title,body,color)
    box(6,1.92,'D   Exploratory and supportive analyses',
        'GSE25066 / reduced-panel response and survival   |   DepMap / CRISPR dependency\nGSE176078 / donor-paired compartments   |   Population SV catalogs / locus context\nMatched SCAN-B somatic rearrangements   |   Copy number, methylation and pathways','#eff2f6')
    ax.text(6,.8,'Genomic scars and copy-number burden are distinct endpoints.\nPopulation SV catalogs do not measure tumor somatic events.',
            ha='center',color='#34495e',fontsize=10)
    for ext in ('svg','png'):
        figure.savefig(dest/f'study_design.{ext}',dpi=350,bbox_inches='tight')
    plt.close(figure)


def run(paths, reference):
    output = paths.output_root
    tables = output/'tables'
    checks = reproduce_comparison(paths.project_root, reference)
    checks.to_csv(tables/'original_vs_regenerated.csv',index=False)
    scanb = pd.read_csv(reference/'cache/scanb/scanb_analysis_cohort.csv').set_index('PD_ID')
    tcga = pd.read_csv(reference/'tables/tcga/analysis_cohort.csv').set_index('patient_id')
    hr = fractional_details(scanb)
    hr.to_csv(tables/'scanb_fractional_logit_diagnostics.csv', index=False)
    historical_logit = pd.read_csv(reference/'tables/scanb/scanb_adjusted_results.csv')
    historical_logit = historical_logit[historical_logit.model.str.startswith('Fractional')]
    for field in ('beta','p','ci_low','ci_high'):
        np.testing.assert_allclose(hr.iloc[:2][field], historical_logit[field], rtol=1e-9, atol=1e-12)

    rna = pd.read_csv(paths.inputs['tcga_rna'], sep='\t').set_index('gene_symbol')
    rna = rna.loc[~rna.index.duplicated(keep=False), list(tcga.rna_sample_id.dropna())].T
    rna = rna.rename(index=tcga.dropna(subset=['rna_sample_id']).reset_index().set_index('rna_sample_id').patient_id)
    scanb_rna = pd.read_csv(reference/'cache/scanb/scanb_required_gene_expression.tsv.gz',
                           sep='\t', index_col=0).T.rename(index=scanb.reset_index().set_index('F_expression_column').PD_ID)
    tcga['stage'] = tcga.stage.astype('category')
    scanb['PAM50_nonBasal'] = scanb.PAM50.map(lambda value: float(value!='Basal') if pd.notna(value) else np.nan)
    outputs = [[],[],[]]
    for name, data, expression, target, panel, label, adjust in [
        ('TCGA',tcga,rna,'HRD_total',PROLIFERATION_GENES,'TCGA_11',('age','stage','purity')),
        *[('SCAN-B',scanb,scanb_rna,target,panel,label,('age','PAM50_nonBasal'))
          for target in ('HRDetect_probability','scarHRD_score')
          for panel,label in [(STAGE4_PROLIFERATION,'SCANB_11'),(PROLIFERATION_GENES,'TCGA_11')]],
    ]:
        for collection, rows in zip(outputs, compare(data,target,expression,panel,label,adjust)):
            collection.extend(dict(cohort=name, **row) for row in rows)
    models, effects, predictions = map(pd.DataFrame, outputs)
    models.to_csv(tables/'matched_models.csv',index=False)
    effects.to_csv(tables/'matched_model_effects.csv',index=False)
    predictions.to_csv(tables/'held_out_predictions.csv',index=False)
    incremental(models,predictions).to_csv(tables/'incremental_comparisons.csv',index=False)
    metabric = pd.read_csv(reference/'tables/metabric/metabric_results.csv')
    schematic(output/'figures',tcga[['HRD_total','candidate_mean_z']].dropna().shape[0],len(scanb),int(metabric.iloc[0].N))
    (output/'validation/analysis_metadata.json').write_text(json.dumps({
        'reference_run':str(reference), 'comparison_items':len(checks),
        'comparison_mismatches':int((~checks.matched).sum()), 'seed':SEED,
        'signature':list(NINE), 'tcga_proliferation':PROLIFERATION_GENES,
        'scanb_proliferation':STAGE4_PROLIFERATION, 'cv_folds':5,
        'cv_scaling':'Fit gene means and population SD on training folds; apply to held-out fold.',
        'scope':'Benchmarks and alternative panels are exploratory; historical scores remain primary.',
        'source_sha256': {name:hashlib.file_digest(path.open('rb'),'sha256').hexdigest()
                          for name,path in paths.inputs.items() if path.is_file()},
    },indent=2),encoding='utf-8')
