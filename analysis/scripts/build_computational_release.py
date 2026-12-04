"""Generate the numerical release from validated computational artifacts."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
from openpyxl import load_workbook

from scripts.build_final_package import export_gene_tables
from src.config import CANDIDATE_GENES, COMPARISON_GENES, PROJECT_ROOT
from src.phase2a import canonical_path
from src.scanb_influence_release import run as influence
from src.stage2 import fit_gene_models

KEYS = ['gene','model','outcome']
METRICS = ['N','beta','p','hc3_p','hc3_ci_low','hc3_ci_high']


def verify_gene_rows(fitted, historical):
    fields = KEYS + METRICS
    new = pd.DataFrame(fitted).set_index(KEYS,verify_integrity=True)
    old = pd.read_csv(historical,float_precision='round_trip').set_index(KEYS,verify_integrity=True)
    if set(new.index)!=set(old.index):
        raise ValueError(f'Historical gene/model identity mismatch: {historical}')
    np.testing.assert_allclose(new.loc[old.index,METRICS],old[METRICS],rtol=1e-9,atol=1e-12)
    np.testing.assert_allclose(new.loc[old.index,'conventional_bh'],old.fdr,rtol=1e-9,atol=1e-12)


def verify_excel(csv_path):
    expected = pd.read_csv(csv_path,float_precision='round_trip')
    with csv_path.with_suffix('.xlsx').open('rb') as stream:
        book = load_workbook(stream,read_only=True,data_only=True)
        values = iter(book.active.values)
        if list(next(values)) != expected.columns.tolist():
            raise ValueError('Excel header differs from CSV')
        actual = pd.DataFrame(values,columns=expected.columns)
    if len(expected)!=len(actual):
        raise ValueError('Excel row count differs from CSV')
    for field in expected:
        if pd.api.types.is_numeric_dtype(expected[field]):
            np.testing.assert_allclose(expected[field],pd.to_numeric(actual[field]),rtol=1e-14,atol=0)
        else:
            pd.testing.assert_series_equal(expected[field].fillna(''),actual[field].fillna(''))


def copy_evidence(project, release):
    outputs=project/'outputs'
    copies={
        'phase2a-v8/tables':[
            'original_vs_regenerated.csv','matched_models.csv','matched_model_effects.csv',
            'incremental_comparisons.csv','scanb_fractional_logit_diagnostics.csv'],
        'phase2a-v5/tables':[
            'population_sv_descriptive.csv','population_sv_loci.csv','hallmark_activity_associations.csv',
            'hallmark_panel_coverage.csv','hallmark_proliferation_models.csv',
            'hallmark_proliferation_effects.csv','tcga_hallmark_enrichment.csv','tcga_partial_coexpression.csv'],
        'phase2a-v9/tables':[
            'scanb_TS228_prediction_comparison.csv','tcga_promoter_expression.csv','tcga_promoter_probes.csv',
            'supporting_cohort_reproduction_checks.csv'],
        'phase2a-v10/tables':['single_cell_p_method_comparison.csv','single_cell/single_cell_results.csv'],
        'phase2a-v11/tables':[p.name for p in (outputs/'phase2a-v11/tables').glob('*.csv')
                             if p.name not in ('tcga_promoter_expression.csv','tcga_promoter_probes.csv')],
        'phase2a-v2/tables/tcga':['primary_hrd_model.csv','proliferation_analysis.csv','adjusted_models.csv',
                                 'secondary_outcomes.csv'],
        'phase2a-v2/tables/scanb':['scanb_primary_results.csv','scanb_adjusted_results.csv'],
        'phase2a-v2/tables/metabric':['metabric_results.csv'],
        'phase2a-v5/tables/gse25066':['gse25066_results.csv'],
        'phase2a-v5/tables/depmap':['depmap_results.csv','depmap_summary.json'],
        'phase2a-v11/figures':['study_design.svg','study_design.png'],
        'phase2a-v5/validation':['population_sv_parameters.json','population_sv_ensembl.json',
                                 'hallmark_provenance.json'],
        'phase2a-v11/validation':['scanb_wgs_provenance.json','scanb_wgs_rearrangement_denominator.csv'],
        'phase2a-v9/validation':['tcga_methylation_provenance.json'],
        'phase2a-v10/validation':['final_task_status.json','final_checksums.csv','final_test_results.txt'],
        'phase2a-v8/validation':['analysis_metadata.json'],
        'phase2a-v2/validation':['preflight.json'],
    }
    manifest=[]
    for folder, names in copies.items():
        for name in names:
            source=canonical_path(outputs/folder/name)
            parts=Path(folder).parts
            dest=release/parts[1]/parts[0]/Path(*parts[2:])/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source,dest)
            with source.open('rb') as f:
                digest=hashlib.file_digest(f,'sha256').hexdigest()
            with dest.open('rb') as f:
                if hashlib.file_digest(f,'sha256').hexdigest()!=digest:
                    raise ValueError(f'Copied output differs from validated source: {source}')
            manifest.append({'source':source.relative_to(project).as_posix(),
                             'release':dest.relative_to(release).as_posix(), 'sha256':digest})
    pd.DataFrame(manifest).to_csv(release/'validation/copied_artifacts.csv',index=False)


def copy_frozen_figures(project, release):
    files = [
        'outputs/phase2a-v2/figures/scanb/HRDetect_probability_diagnostics.png',
        'outputs/phase2a-v2/figures/scanb/scarHRD_score_diagnostics.png',
        'outputs/phase2a-v2/figures/tcga/figure1_hrd_scatter.png',
        'outputs/phase2a-v2/figures/tcga/figure6_proliferation.png',
        'outputs/phase2a-v5/figures/depmap/depmap_volcano.png',
    ]
    records = []
    for filename in files:
        source = canonical_path(project/filename)
        destination = release/'figures'/source.name
        with source.open('rb') as reader, destination.open('xb') as writer:
            shutil.copyfileobj(reader, writer)
        with destination.open('rb') as stream:
            digest = hashlib.file_digest(stream,'sha256').hexdigest()
        records.append({'source':filename,'release':destination.relative_to(release).as_posix(),
                        'sha256':digest})
    pd.DataFrame(records).to_csv(release/'validation/copied_figures.csv',index=False,mode='x')


def generate(number):
    project=canonical_path(PROJECT_ROOT)
    release=canonical_path(project/'outputs'/f'tnbc-sv-computational-release-v{number}')
    release.mkdir()
    for name in ('tables','figures','validation'):
        (release/name).mkdir()
    reference=project/'outputs/phase2a-v2/tables/tcga'
    cohort=pd.read_csv(reference/'analysis_cohort.csv',float_precision='round_trip')
    candidate,comparators=fit_gene_models(cohort)
    if [r['gene'] for r in candidate]!=list(CANDIDATE_GENES) or len(comparators)!=2*len(COMPARISON_GENES):
        raise ValueError('Unexpected gene family membership')
    verify_gene_rows(candidate,project/'outputs/v2/stage2/single_gene_results.csv')
    verify_gene_rows(comparators,project/'outputs/v2/stage2/canonical_comparison.csv')
    corrected=export_gene_tables(release/'tables',candidate,comparators)
    prior=pd.read_csv(reference/'bh_candidate_single.csv').set_index(KEYS)
    current=corrected[corrected.family=='candidate_single'].set_index(KEYS)
    np.testing.assert_allclose(current.loc[prior.index,'hc3_bh'],prior.hc3_bh,rtol=1e-9,atol=1e-12)
    for path in (release/'tables').glob('bh_*.csv'):
        verify_excel(path)
    influence(project,release)
    copy_evidence(project,release)
    copy_frozen_figures(project,release)
    print(release)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version',type=int,required=True)
    args=parser.parse_args()
    if args.version < 1:
        parser.error('version must be positive')
    generate(args.version)
