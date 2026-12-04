"""Matched-sample in-sample and held-out candidate/proliferation comparisons."""
import numpy as np
import pandas as pd
from scipy.special import xlogy
from sklearn.model_selection import KFold
import statsmodels.api as sm

from .config import CANDIDATE_GENES
from .covariates import PROLIFERATION_GENES
from .stage4_scanb import STAGE4_PROLIFERATION

SEED = 20260909
NINE = tuple(CANDIDATE_GENES)
EIGHT = tuple(gene for gene in NINE if gene != 'HORMAD1')
MODELS = {
    'proliferation': ('proliferation',),
    'nine': ('nine',),
    'eight': ('eight',),
    'HORMAD1': ('HORMAD1',),
    'nine_plus_proliferation': ('nine', 'proliferation'),
    'HORMAD1_plus_proliferation': ('HORMAD1', 'proliferation'),
    'eight_plus_proliferation': ('eight', 'proliferation'),
    'HORMAD1_plus_eight': ('HORMAD1', 'eight'),
    'HORMAD1_plus_eight_proliferation': ('HORMAD1', 'eight', 'proliferation'),
    **{f'omit_{g}': (f'omit_{g}',) for g in NINE},
}


def score_matrix(train, target, panels):
    """Use the same training means and population SDs for both partitions."""
    sd = train.std(ddof=0)
    if not (sd > 0).all():
        raise ValueError('Constant expression gene in scoring reference')
    z = (target - train.mean()) / sd
    return pd.DataFrame({name: z[list(genes)].mean(axis=1) for name, genes in panels.items()})


def fit(y, x, bounded):
    design = sm.add_constant(x, has_constant='add').astype(float)
    if np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError('Rank deficient benchmark design')
    if bounded:
        result = sm.GLM(y, design, family=sm.families.Binomial()).fit(cov_type='HC0')
        if not result.converged:
            raise ValueError('Fractional logit did not converge')
        return result
    return sm.OLS(y, design).fit(cov_type='HC3', use_t=True)


def loss(y, prediction, bounded):
    if bounded:
        mu = np.clip(np.asarray(prediction), 1e-15, 1-1e-15)
        y = np.asarray(y)
        return 2*(xlogy(y, y/mu) + xlogy(1-y, (1-y)/(1-mu)))
    return (np.asarray(y)-np.asarray(prediction))**2


def panel_map(proliferation):
    return {'nine': NINE, 'eight': EIGHT, 'HORMAD1': ('HORMAD1',),
            'proliferation': proliferation,
            **{f'omit_{g}': tuple(x for x in NINE if x != g) for g in NINE}}


def compare(cohort, target, expression, proliferation, panel_label, covariates):
    bounded = target == 'HRDetect_probability'
    panels = panel_map(proliferation)
    genes = sorted(set(NINE) | set(proliferation))
    raw = expression[genes].reindex(cohort.index)
    if not raw.index.is_unique:
        raise ValueError('Duplicate expression identifiers')
    rows, estimates, predictions = [], [], []
    for scope, required in [('headline_matched', ()), ('covariate_matched', covariates)]:
        y_and_cov = cohort[[target, *required]].dropna()
        ids = y_and_cov.index.intersection(raw.dropna().index)
        complete = raw.loc[ids]
        y = y_and_cov.loc[ids, target]
        cov = y_and_cov.loc[ids, list(required)]
        if required:
            cov = pd.get_dummies(cov, dtype=float, drop_first=True)
        # Full-sample models use all available expression for their historical cohort reference.
        full = score_matrix(raw.dropna(), complete, panels).join(cov)
        correlation = full[['nine', 'proliferation']].corr().iloc[0, 1]
        specs = dict(MODELS)
        if required:
            specs['proliferation_plus_covariates'] = ('proliferation', *cov.columns)
            specs['nine_plus_proliferation_covariates'] = ('nine', 'proliferation', *cov.columns)
        folds = KFold(n_splits=5, shuffle=True, random_state=SEED)
        for label, predictors in specs.items():
            predictors = list(predictors)
            model = fit(y, full[predictors], bounded)
            cv = np.full(len(y), np.nan)
            for fold, (train, test) in enumerate(folds.split(complete), start=1):
                train_raw, test_raw = complete.iloc[train], complete.iloc[test]
                train_x = score_matrix(train_raw, train_raw, panels).join(cov).loc[:, predictors]
                test_x = score_matrix(train_raw, test_raw, panels).join(cov).loc[:, predictors]
                cv_model = fit(y.iloc[train], train_x, bounded)
                cv[test] = cv_model.predict(sm.add_constant(test_x, has_constant='add'))
                for sample, observed, predicted in zip(test_raw.index, y.iloc[test], cv[test]):
                    predictions.append(dict(endpoint=target, panel=panel_label, scope=scope,
                                            model=label, fold=fold, sample_id=sample,
                                            observed=observed, predicted=predicted))
            rows.append(dict(endpoint=target, panel=panel_label, scope=scope, model=label,
                             n=len(y), candidate_proliferation_pearson=correlation,
                             candidate_proliferation_vif=1/(1-correlation**2),
                             r_squared=None if bounded else model.rsquared,
                             in_sample_loss=loss(y, model.fittedvalues, bounded).mean(),
                             held_out_loss=loss(y, cv, bounded).mean(),
                             loss='mean_binomial_deviance' if bounded else 'mean_squared_error',
                             family='fractional_logit_HC0' if bounded else 'OLS_HC3',
                             formula=target+' ~ '+' + '.join(predictors)))
            for variable in predictors:
                ci = model.conf_int().loc[variable]
                estimates.append(dict(endpoint=target, panel=panel_label, scope=scope, model=label,
                                      n=len(y), variable=variable, beta=model.params[variable],
                                      se=model.bse[variable], ci_low=ci.iloc[0], ci_high=ci.iloc[1],
                                      p=model.pvalues[variable]))
    return rows, estimates, predictions
