"""Exploratory Hallmark proliferation sensitivity and pathway associations."""
import hashlib
import json
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, t
from sklearn.model_selection import KFold
import statsmodels.api as sm

from .covariates import PROLIFERATION_GENES
from .phase2a_benchmark import NINE, SEED, compare, fit, loss, score_matrix
from .stage4_scanb import STAGE4_PROLIFERATION, stream_expression
from .statistics import bh

HALLMARK = ('https://data.broadinstitute.org/gsea-msigdb/msigdb/release/'
            '2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt')


def coexpression_enrichment(expression, cohort, sets):
    x = expression.reindex(cohort.index)
    keep = x.notna().all() & (x.std(ddof=0)>0)
    universe = set(x.columns[keep])-set(NINE)-set(PROLIFERATION_GENES)
    x = x[sorted(universe)].to_numpy()
    design = np.column_stack([np.ones(len(cohort)),cohort.proliferation])
    q, _ = np.linalg.qr(design)
    x -= q @ (q.T @ x)
    y = cohort.candidate_mean_z.to_numpy()
    y = y-q @ (q.T @ y)
    denom = np.sqrt((x*x).sum(axis=0)*(y@y))
    eligible = denom>0
    genes = np.array(sorted(universe))[eligible]
    r = np.clip((y@x[:,eligible])/denom[eligible], -1+1e-15, 1-1e-15)
    df = len(y)-3
    p_values = 2*t.sf(abs(r)*np.sqrt(df/(1-r*r)),df)
    q_values = bh(p_values)
    selected = set(genes[(r>0)&(q_values<.05)])
    universe = set(genes)
    rows = []
    for name, panel in sets.items():
        panel = universe.intersection(panel)
        a = len(selected & panel)
        b = len(panel)-a
        c = len(selected)-a
        d = len(universe)-a-b-c
        odds, p = fisher_exact([[a,b],[c,d]],alternative='greater')
        rows.append(dict(pathway=name,n=len(y),universe=len(universe),pathway_genes=len(panel),
                         selected=len(selected),overlap=a,odds_ratio=odds,p=p))
    for row, adjusted in zip(rows,bh([r['p'] for r in rows])):
        row['bh']=adjusted
    return rows, pd.DataFrame(dict(gene=genes,partial_r=r,p=p_values,bh=q_values))


def published_comparator(cohort, expression):
    output = []
    for target in ('HRDetect_probability','scarHRD_score'):
        yx = cohort[[target,'TS228_HRDcentroid','candidate_mean_z','proliferation_mean_z']].dropna()
        panels = {'candidate_mean_z':NINE,'proliferation_mean_z':STAGE4_PROLIFERATION}
        inputs = expression.reindex(yx.index)[sorted(set(NINE)|set(STAGE4_PROLIFERATION))]
        yx = yx.loc[inputs.dropna().index]
        inputs = inputs.loc[yx.index]
        y = yx[target]
        bounded = target=='HRDetect_probability'
        for predict in [('TS228_HRDcentroid',),('candidate_mean_z',),
                        ('TS228_HRDcentroid','candidate_mean_z'),
                        ('TS228_HRDcentroid','proliferation_mean_z'),
                        ('TS228_HRDcentroid','proliferation_mean_z','candidate_mean_z')]:
            x = yx[list(predict)]
            model = fit(y,x,bounded)
            prediction = np.empty(len(y))
            for train,test in KFold(n_splits=5,shuffle=True,random_state=SEED).split(inputs):
                train_raw = inputs.iloc[train]
                train_x = score_matrix(train_raw,train_raw,panels).join(yx[['TS228_HRDcentroid']])
                test_x = score_matrix(train_raw,inputs.iloc[test],panels).join(yx[['TS228_HRDcentroid']])
                cv_fit = fit(y.iloc[train],train_x[list(predict)],bounded)
                prediction[test] = cv_fit.predict(sm.add_constant(test_x[list(predict)],has_constant='add'))
            for variable in predict:
                ci = model.conf_int().loc[variable]
                output.append(dict(endpoint=target, n=len(y), model=' + '.join(predict),
                                   term=variable,beta=model.params[variable],p=model.pvalues[variable],
                                   ci_low=ci.iloc[0],ci_high=ci.iloc[1],
                                   r_squared=None if bounded else model.rsquared,
                                   mean_loss=loss(y,model.fittedvalues,bounded).mean(),
                                   held_out_loss=loss(y,prediction,bounded).mean(),
                                   status='same-cohort available published centroid comparison; independent external performance unverified'))
    return output


def run(paths, reference):
    output = paths.output_root
    with urlopen(HALLMARK, timeout=30) as response:
        content = response.read(1_000_001)
    if len(content)>1_000_000:
        raise ValueError('Unexpected Hallmark reference size')
    (output/'cache/hallmark_2025_1_symbols.gmt').write_bytes(content)
    sets = {}
    for line in content.decode('utf-8').splitlines():
        name, _, *genes = line.split('\t')
        sets[name] = genes
    panel_names = ('HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT','HALLMARK_DNA_REPAIR')
    tcga = pd.read_csv(reference/'tables/tcga/analysis_cohort.csv').set_index('patient_id')
    matrix = pd.read_csv(paths.inputs['tcga_rna'],sep='\t')
    unique = matrix.loc[(~matrix.gene_symbol.duplicated(keep=False))&(matrix.gene_type=='protein_coding')]
    rna = unique.set_index('gene_symbol')[tcga.rna_sample_id.dropna()].T
    rna = rna.rename(index=tcga.reset_index().dropna(subset=['rna_sample_id']).set_index('rna_sample_id').patient_id)
    scanb = pd.read_csv(reference/'cache/scanb/scanb_analysis_cohort.csv').set_index('PD_ID')
    wanted=set(NINE) | set(STAGE4_PROLIFERATION) | {gene for name in panel_names for gene in sets[name]}
    scanb_rna, _ = stream_expression(paths.inputs['scanb_expression'],scanb.F_expression_column.tolist(),wanted=wanted)
    scanb_rna = scanb_rna.T.rename(index=scanb.reset_index().set_index('F_expression_column').PD_ID)
    pd.DataFrame(published_comparator(scanb, scanb_rna)).to_csv(output/'tables/scanb_published_TS228_benchmark.csv',index=False)
    records, cov_results, coverage, pathway_assoc = [], [], [], []
    for cohort, data, expression, targets in [
        ('TCGA',tcga,rna,['HRD_total']),('SCAN-B',scanb,scanb_rna,['HRDetect_probability','scarHRD_score']),
    ]:
        for label in panel_names:
            excluded = set(NINE)
            panel = tuple(g for g in sets[label] if g not in excluded and g in expression and expression[g].std(ddof=0)>0)
            coverage.append(dict(cohort=cohort,pathway=label,represented=len(panel),source_n=len(sets[label]),genes=';'.join(panel)))
            projected = expression[list(panel)].reindex(data.index)
            z = ((projected-projected.mean())/projected.std(ddof=0)).mean(axis=1,skipna=False)
            key = 'proliferation' if cohort=='TCGA' else 'proliferation_mean_z'
            merged = data[['candidate_mean_z',key]].assign(pathway=z).dropna()
            mod = fit(merged.pathway,merged[['candidate_mean_z',key]],False)
            ci = mod.conf_int().loc['candidate_mean_z']
            pathway_assoc.append(dict(cohort=cohort,pathway=label,n=len(merged),beta=mod.params.candidate_mean_z,
                                      hc3_p=mod.pvalues.candidate_mean_z,ci_low=ci.iloc[0],ci_high=ci.iloc[1]))
            if label.endswith('DNA_REPAIR'):
                continue
            for target in targets:
                models,effects,_ = compare(data,target,expression,panel,label,())
                records.extend(dict(cohort=cohort,**row) for row in models if row['scope']=='headline_matched')
                cov_results.extend(dict(cohort=cohort,**row) for row in effects if row['scope']=='headline_matched')
    for group in ('TCGA','SCAN-B'):
        entries=[r for r in pathway_assoc if r['cohort']==group]
        for row, q in zip(entries,bh([r['hc3_p'] for r in entries])):
            row['bh']=q
    pd.DataFrame(records).to_csv(output/'tables/hallmark_proliferation_models.csv',index=False)
    pd.DataFrame(cov_results).to_csv(output/'tables/hallmark_proliferation_effects.csv',index=False)
    pd.DataFrame(coverage).to_csv(output/'tables/hallmark_panel_coverage.csv',index=False)
    pd.DataFrame(pathway_assoc).to_csv(output/'tables/hallmark_activity_associations.csv',index=False)
    matched = tcga[['candidate_mean_z','proliferation']].dropna()
    enrichment, genes = coexpression_enrichment(rna,matched,sets)
    pd.DataFrame(enrichment).to_csv(output/'tables/tcga_hallmark_enrichment.csv',index=False)
    genes.to_csv(output/'tables/tcga_partial_coexpression.csv',index=False)
    (output/'validation/hallmark_provenance.json').write_text(json.dumps({
        'url':HALLMARK,'sha256':hashlib.sha256(content).hexdigest(),
        'overrepresentation':'One-sided Fisher over 50 sets; universe is uniquely symbol-mapped variable complete-case protein coding genes, excluding signature and proliferation genes.',
        'selection':'Positive partial Pearson coexpression after proliferation adjustment and genome-wide BH q<0.05.',
        'scores':'Candidate genes excluded from pathway panels; available nonconstant genes averaged after z-scoring.',
    },indent=2),encoding='utf-8')
