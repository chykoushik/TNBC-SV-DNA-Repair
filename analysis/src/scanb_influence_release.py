"""Sensitivity-only influence analysis of the validated SCAN-B HRDetect cohort."""
import json

import numpy as np
import pandas as pd
import statsmodels.api as sm

from .config import CANDIDATE_GENES
from .phase2a_benchmark import fit
from .stage4_scanb import biological_key

OUTCOME = 'HRDetect_probability'
SCORE = 'candidate_mean_z'
PROLIFERATION = 'proliferation_mean_z'


def fit_sensitivity(data, model, adjusted):
    predictors = [SCORE, PROLIFERATION] if adjusted else [SCORE]
    y, x = data[OUTCOME], data[predictors]
    if model == 'Huber RLM':
        fitted = sm.RLM(y, sm.add_constant(x), M=sm.robust.norms.HuberT()).fit(cov='H1')
        method = 'Huber T (1.345), H1 covariance, asymptotic normal inference'
    else:
        fitted = fit(y, x, model == 'Fractional logit')
        method = 'HC0 quasi-likelihood' if model == 'Fractional logit' else 'HC3 t inference'
    ci = fitted.conf_int().loc[SCORE]
    predictions = fitted.predict()
    result = dict(model=model, adjusted=adjusted, n=len(data), beta=fitted.params[SCORE],
                  se=fitted.bse[SCORE], ci_low=ci.iloc[0], ci_high=ci.iloc[1],
                  p=fitted.pvalues[SCORE], inference=method,
                  fitted_min=min(predictions), fitted_max=max(predictions),
                  scale='logit conditional mean' if model=='Fractional logit' else 'probability units',
                  formula=OUTCOME+' ~ '+' + '.join(predictors))
    return fitted, result


def mapping_checks(cohort, mapping, expression, original_crosswalk):
    fields = ['PD_ID', 'GEO_accession', 'GEO_external_ID', 'F_expression_column', 'age']
    matched = mapping[mapping.mapping_status.eq('mapped')]
    for field in fields[:-1]:
        if matched[field].isna().any() or matched[field].duplicated().any():
            raise ValueError(f'Missing or duplicate mapped identifier: {field}')
    joined = cohort.merge(matched[fields+['HRD_RBA']],on=fields,how='left',validate='one_to_one')
    key_ok = (joined.HRD_RBA == joined.RBA) & joined.RBA.map(biological_key).eq(
        joined.GEO_external_ID.map(biological_key))
    if not key_ok.all():
        raise ValueError('Cohort and sample mapping differ')
    crosswalk = original_crosswalk.set_index('PD_ID').original_crosswalk_agrees
    if not crosswalk.reindex(joined.PD_ID).eq(True).all():
        raise ValueError('Original source crosswalk does not agree')
    genes = list(CANDIDATE_GENES)
    ids = cohort.F_expression_column.tolist()
    raw = expression.loc[genes,ids].T
    z = (raw-raw.mean())/raw.std(ddof=0)
    np.testing.assert_allclose(z.mean(axis=1), cohort[SCORE], rtol=1e-10, atol=1e-12)
    return joined[fields].assign(mapping_keys_agree=key_ok, wgs_crosswalk_agrees=True,
                                  candidate_score_recomputed=True)


def analyze(cohort, previous):
    if len(cohort)!=225 or cohort[[OUTCOME,SCORE,PROLIFERATION]].isna().any().any():
        raise ValueError('Unexpected SCAN-B eligible analysis denominator')
    if not cohort[OUTCOME].between(0,1).all() or cohort.PD_ID.duplicated().any():
        raise ValueError('Invalid probability or duplicate subject')
    cohort = cohort.set_index('PD_ID',drop=False)
    models, base, diagnostics = {}, [], cohort[['PD_ID','RBA','GEO_accession','F_expression_column',
                                              OUTCOME,SCORE,PROLIFERATION]].copy()
    for key, name, adjusted in [('original','OLS',False),('adjusted','OLS',True),
                                ('fractional','Fractional logit',True)]:
        fitted,result=fit_sensitivity(cohort,name,adjusted)
        models[key]=fitted
        if key=='fractional':
            influence=fitted.get_influence(observed=False)
            resid=fitted.resid_pearson
            dfbeta=influence.dfbetas[:,1]
        else:
            influence=fitted.get_influence()
            resid=influence.resid_studentized_internal
            dfbeta=influence.dfbetas[:,1]
        p=len(fitted.params)
        leverage=influence.hat_matrix_diag
        diagnostics[key+'_fitted']=fitted.fittedvalues
        diagnostics[key+'_leverage']=leverage
        diagnostics[key+'_residual']=resid
        diagnostics[key+'_cooks_d']=influence.cooks_distance[0]
        diagnostics[key+'_candidate_dfbeta']=dfbeta
        diagnostics[key+'_high_leverage']=leverage>2*p/len(cohort)
        diagnostics[key+'_large_residual']=abs(resid)>2
    original=diagnostics.original_cooks_d.gt(4/len(cohort))
    np.testing.assert_allclose(diagnostics.original_cooks_d,
                              previous.set_index('PD_ID').reindex(cohort.index).cooks_distance,
                              rtol=1e-9,atol=1e-12)
    old_set=set(previous.loc[previous.influential,'PD_ID'])
    if set(diagnostics.loc[original,'PD_ID']) != old_set:
        raise ValueError('Original Cook exclusion set changed')
    diagnostics['original_cook_flag']=original
    diagnostics['adjusted_cook_flag']=diagnostics.adjusted_cooks_d.gt(4/len(cohort))
    diagnostics['fractional_cook_flag']=diagnostics.fractional_cooks_d.gt(4/len(cohort))
    diagnostics['original_outcome_percentile']=cohort[OUTCOME].rank(pct=True)
    for feature in (SCORE,PROLIFERATION):
        diagnostics[feature+'_percentile']=cohort[feature].rank(pct=True)
    masks = {
        'all_eligible': np.ones(len(cohort),dtype=bool),
        'exclude_original_unadjusted_cook': ~original,
        'exclude_adjusted_ols_cook': ~diagnostics.adjusted_cook_flag,
        'exclude_adjusted_fractional_cook': ~diagnostics.fractional_cook_flag,
    }
    for subset, mask in masks.items():
        data=cohort.loc[mask]
        for model in ('OLS','Fractional logit','Huber RLM'):
            for adjusted in (False,True):
                _,row=fit_sensitivity(data,model,adjusted)
                base.append(dict(subset=subset, excluded_n=len(cohort)-len(data),
                                 analysis_role='primary-reference' if subset=='all_eligible' and model=='OLS' else 'sensitivity-only',
                                 **row))
    deletions=[]
    for model in ('OLS','Fractional logit'):
        for sample in cohort.index:
            _,row=fit_sensitivity(cohort.drop(sample),model,True)
            deletions.append(dict(subject=sample, deletion='leave_one_out', **row))
        for sample in sorted(old_set):
            mask=(~original) | (cohort.index==sample)
            _,row=fit_sensitivity(cohort.loc[mask],model,True)
            deletions.append(dict(subject=sample, deletion='restore_one_to_exclusion_set', **row))
    return pd.DataFrame(base), diagnostics.reset_index(drop=True), pd.DataFrame(deletions)


def run(project, release):
    run = project/'outputs/phase2a-v2'
    output = release/'tables'
    cache = run/'cache/scanb'
    cohort=pd.read_csv(cache/'scanb_analysis_cohort.csv',float_precision='round_trip')
    reference=pd.read_csv(run/'tables/scanb/scanb_diagnostics.csv')
    reference=reference[reference.outcome.eq(OUTCOME)]
    mapping=pd.read_csv(cache/'scanb_sample_mapping.csv',float_precision='round_trip')
    expression=pd.read_csv(cache/'scanb_required_gene_expression.tsv.gz',sep='\t',index_col=0)
    crosswalk=pd.read_csv(project/'outputs/phase2a-v11/validation/scanb_original_crosswalk.csv')
    qc=mapping_checks(cohort,mapping,expression,crosswalk)
    fits, diagnostics, deletions=analyze(cohort,reference)
    archived=pd.read_csv(run/'tables/scanb/scanb_adjusted_results.csv')
    reference_rows=archived[(archived.outcome==OUTCOME)&archived.model.isin(['proliferation','Fractional logit adjusted'])]
    for name, original_label, input_p in [
        ('OLS','proliferation','hc3_p'),('Fractional logit','Fractional logit adjusted','p')
    ]:
        observed=fits[(fits.model==name)&fits.adjusted&(fits.subset=='all_eligible')].iloc[0]
        old=reference_rows[reference_rows.model==original_label].iloc[0]
        low,high=('hc3_ci_low','hc3_ci_high') if name=='OLS' else ('ci_low','ci_high')
        np.testing.assert_allclose([observed.n,observed.beta,observed.p,observed.ci_low,observed.ci_high],
                                   [old.N,old.beta,old[input_p],old[low],old[high]],rtol=1e-9,atol=1e-12)
    diagnostics=diagnostics.merge(qc,on=['PD_ID','GEO_accession','F_expression_column'],validate='one_to_one')
    fits.to_csv(output/'scanb_hrdetect_influence_models.csv',index=False)
    diagnostics.to_csv(output/'scanb_hrdetect_observation_diagnostics.csv',index=False)
    diagnostics[diagnostics.original_cook_flag].to_csv(output/'scanb_hrdetect_original_10.csv',index=False)
    deletions.to_csv(output/'scanb_hrdetect_case_deletion.csv',index=False)
    (release/'validation/scanb_influence_settings.json').write_text(json.dumps({
        'n':len(cohort),'original_influential_n':int(diagnostics.original_cook_flag.sum()),
        'cook_threshold':4/len(cohort),
        'diagnostic_thresholds':'Cook >4/n; leverage >2p/n; absolute studentized/ Pearson residual >2.',
        'analysis_role':'All eligible cases retained as reference. Case exclusions are sensitivity-only.',
        'quality_scope':'Validated cohort and GEO mapping, original WGS crosswalk, candidate expression archive and bounds. No independent pathology or assay remeasurement.',
        'robust_linear_limit':'Huber M-estimation may reduce residual effects; it does not enforce bounded predictions.',
    },indent=2),encoding='utf-8')
