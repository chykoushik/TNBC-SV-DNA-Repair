"""Independently recorded additional cohort, SV and genomic association tasks."""
import json
import shutil
import tarfile
import traceback

import numpy as np
import pandas as pd

from .config import CANDIDATE_GENES
from .phase2a import canonical_path
from .statistics import bh, fit_model


def single_cell(source, output, project):
    from .stage3_single_cell import analyze
    sidecars = output/'cache/single_cell'
    sidecars.mkdir()
    names = {'metadata.csv','count_matrix_barcodes.tsv','count_matrix_genes.tsv'}
    with tarfile.open(source, 'r|gz') as archive:
        for member in archive:
            prefix, _, name = member.name.partition('/')
            if prefix != 'Wu_etal_2021_BRCA_scRNASeq' or name not in names:
                continue
            if not member.isfile() or member.size > 20_000_000:
                raise ValueError(f'Unexpected sidecar type or size: {member.name}')
            with archive.extractfile(member) as reader, (sidecars/name).open('xb') as writer:
                shutil.copyfileobj(reader, writer)
            names.remove(name)
            if not names:
                break
    if names:
        raise ValueError(f'Missing single-cell sidecars: {sorted(names)}')
    analyze(project, source=source, loose=sidecars, dest=output/'tables/single_cell')


def molecular(paths, reference):
    scanb = pd.read_csv(reference/'cache/scanb/scanb_analysis_cohort.csv')
    tcga = pd.read_csv(reference/'tables/tcga/analysis_cohort.csv')
    metabric = pd.read_csv(reference/'tables/metabric/metabric_analysis_cohort.csv').set_index('Sample ID')
    header = pd.read_csv(paths.inputs['metabric_cna'],sep='\t',nrows=0)
    samples = sorted(metabric.index.intersection(header.columns))
    dna = pd.read_csv(paths.inputs['metabric_cna'],sep='\t',usecols=['Hugo_Symbol',*samples])
    dna = dna[dna.Hugo_Symbol.isin(CANDIDATE_GENES)].groupby('Hugo_Symbol').median().T
    results = {}
    for gene in dna:
        data = metabric.join(dna[[gene]].rename(columns={gene:'discrete_CNA'}))
        row = fit_model(data.reset_index(drop=True),outcome=gene+'_z',predictor='discrete_CNA',
                        covariates=('age','proliferation'), label='cis_CNA_adjusted')[0]
        results.setdefault('METABRIC_cis_CNA',[]).append(dict(gene=gene, **row))
    for name, data, cov, fields in [
        ('TCGA_phenotypes',tcga,'proliferation',('FGA','aneuploidy','LOH_fraction','WGD')),
        ('SCANB_features',scanb,'proliferation_mean_z',('SBS3','SV3','SV5','delMH','CN17_proportion','RAD51_foci')),
    ]:
        for field in fields:
            for adjust in [(),(cov,)]:
                row=fit_model(data,outcome=field,covariates=adjust,binary=field=='WGD',
                              label='proliferation_adjusted' if adjust else 'unadjusted')[0]
                results.setdefault(name+('_adjusted' if adjust else '_unadjusted'),[]).append(row)
    rows=[]
    for family, values in results.items():
        for row, q in zip(values,bh([r.get('hc3_p',r['p']) for r in values])):
            rows.append(dict(family=family,family_size=len(values),bh=q,**row))
    pd.DataFrame(rows).to_csv(paths.output_root/'tables/exploratory_molecular_associations.csv',index=False)
    # Unknown TCGA samples stay unknown. These columns represent data availability, not negatives.
    statuses=pd.DataFrame([
        {'cohort':'TCGA', 'matched_primary':int(tcga[['HRD_total','candidate_mean_z']].dropna().shape[0]),
         'joint_status_available':int(tcga[['BRCA1_altered','BRCA2_altered']].notna().all(axis=1).sum())},
    ])
    statuses['classification']='Unknown when no verified joint coverage, germline and allele-specific status'
    statuses.to_csv(paths.output_root/'tables/tcga_brca12_availability.csv',index=False)


def run(paths, reference):
    from .population_sv import run as population_sv
    from .stage3_patient import gse25066
    from .stage3_functional import functional_results
    from .phase2a_pathways import run as pathways

    output, project = paths.output_root, paths.project_root
    dataset = canonical_path(paths.input_root/'dataset')
    tasks = [
        ('population_SV',lambda:population_sv(output,dataset)),
        ('GSE25066',lambda:gse25066(project,source=canonical_path(dataset/'GSE25066_series_matrix.txt.gz'),
                                  dest=output/'tables/gse25066')),
        ('DepMap',lambda:functional_results(project,dest=output/'tables/depmap',figdir=output/'figures/depmap')),
        ('GSE176078',lambda:single_cell(canonical_path(dataset/'GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz'),output,project)),
        ('pathways',lambda:pathways(paths,reference)),
    ]
    run_tasks(output, tasks)


def run_tasks(output, tasks):
    failed = []
    with (output/'results/run_status.jsonl').open('x',encoding='utf-8') as status:
        for name, task in tasks:
            try:
                task()
            except Exception as error:
                traceback.print_exc()
                failed.append(name)
                row={'stage':name,'status':'failed','error':str(error)}
            else:
                row={'stage':name,'status':'completed'}
            status.write(json.dumps(row)+'\n')
            status.flush()
    if failed:
        raise RuntimeError('Failed tasks: ' + ', '.join(failed))

def finish(paths, reference):
    from .scanb_wgs import run as wgs
    from .tcga_promoter import promoter_associations
    from .phase2a_validate import schematic

    output = paths.output_root
    populations = canonical_path(paths.project_root/'outputs/phase2a-v5')

    def figure():
        tcga = pd.read_csv(reference/'tables/tcga/primary_hrd_model.csv')
        scanb = pd.read_csv(reference/'tables/scanb/scanb_primary_results.csv')
        metabric = pd.read_csv(reference/'tables/metabric/metabric_results.csv')
        schematic(output/'figures',int(tcga.iloc[0].N),int(scanb.iloc[0].N),int(metabric.iloc[0].N))

    run_tasks(output, [
        ('SCANB_WGS', lambda:wgs(paths,reference)),
        ('molecular', lambda:molecular(paths,reference)),
        ('TCGA_methylation', lambda:promoter_associations(paths,reference,populations)),
        ('study_design_figure', figure),
    ])

def additional_validation(paths, reference):
    from .phase2a_pathways import published_comparator
    from .tcga_promoter import promoter_associations

    output = paths.output_root
    project = paths.project_root
    prior = canonical_path(project/'outputs/phase2a-v5')

    def compare_secondary():
        checks = []
        for folder, filename, keys in [
            ('gse25066','gse25066_results.csv',['endpoint','gene']),
            ('depmap','depmap_results.csv',['dependency']),
            ('single_cell','single_cell_results.csv',['population','endpoint','gene']),
        ]:
            old = pd.read_csv(project/'outputs/v2/stage3'/filename)
            new = pd.read_csv(prior/'tables'/folder/filename)
            both = old.merge(new,on=keys,how='outer',suffixes=('_old','_new'),validate='one_to_one',indicator=True)
            metrics = [c for c in old.select_dtypes('number') if c not in keys and c in new]
            for metric in metrics:
                agree = (both._merge=='both') & np.isclose(both[metric+'_old'],both[metric+'_new'],rtol=1e-9,atol=1e-12,equal_nan=True)
                checks.append(dict(source=folder,metric=metric,rows=len(agree),matched=int(agree.sum()),
                                   unmatched=int((~agree).sum())))
        pd.DataFrame(checks).to_csv(output/'tables/supporting_cohort_reproduction_checks.csv', index=False)

    def ts228():
        scanb=pd.read_csv(reference/'cache/scanb/scanb_analysis_cohort.csv').set_index('PD_ID')
        expr=pd.read_csv(reference/'cache/scanb/scanb_required_gene_expression.tsv.gz',sep='\t',index_col=0).T
        expr=expr.rename(index=scanb.reset_index().set_index('F_expression_column').PD_ID)
        pd.DataFrame(published_comparator(scanb,expr)).to_csv(output/'tables/scanb_TS228_prediction_comparison.csv',index=False)

    run_tasks(output, [
        ('secondary_cohort_validation', compare_secondary),
        ('TS228_prediction_comparison', ts228),
        ('TCGA_methylation_coverage_sensitivity', lambda:promoter_associations(paths,reference,prior)),
    ])

def single_cell_check(paths, reference):
    from .stage3_single_cell import analyze

    project, output = paths.project_root, paths.output_root
    prior = canonical_path(project/'outputs/phase2a-v5')
    folder = prior/'tables/single_cell'
    dest = output/'tables/single_cell'
    counts = pd.read_csv(folder/'single_cell_pseudobulk_counts.csv')
    analyze(project, loose=prior/'cache/single_cell', dest=dest, raw=counts)
    keys = ['population','endpoint','gene']
    files = {
        'archive':project/'outputs/v2/stage3/single_cell_results.csv',
        'rerun_auto':folder/'single_cell_results.csv',
        'explicit':dest/'single_cell_results.csv',
    }
    comparisons = []
    for role,path in files.items():
        frame = pd.read_csv(path).set_index(keys)
        fields = ['N','effect','ci_low','ci_high','p','fdr']
        if role == 'explicit':
            fields.append('p_method')
        comparisons.append(frame[fields].add_prefix(role+'_'))
    table = pd.concat(comparisons,axis=1,join='outer').reset_index()
    for field in ('N','effect','ci_low','ci_high'):
        np.testing.assert_allclose(table['archive_'+field],table['explicit_'+field],
                                   rtol=1e-9,atol=1e-12,equal_nan=True)
    table.to_csv(output/'tables/single_cell_p_method_comparison.csv',index=False)
