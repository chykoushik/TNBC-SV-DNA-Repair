"""Bounded, checksum-verified SCAN-B WGS supplement integration."""
import hashlib
import json
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

from .config import CANDIDATE_GENES
from .phase2a_benchmark import fit
from .population_sv import overlap
from .stage3_patient import cox
from .stage4_scanb import biological_key
from .statistics import bh, fit_model

DATASET = 'https://data.mendeley.com/datasets/2mn4ctdpxp/3'
FILES = {
    'clinical.xlsx': ('0ce0fb00-a330-43ed-a023-c6809981a3e9',368719,'46580bf0e3d051f902340d2e5862b3e15d4956b07990080061005cbe3c529128'),
    'drivers.csv': ('a792ba6c-5ce5-4be3-98cc-be472f87d6de',93387,'ad20f597766c086805f076ac7a61d7a7b78c21048a77185374f143bf3bde74a5'),
    'rearrangements.tsv': ('02a38cca-973d-48ca-8710-821a775d623a',3050924,'734ccb8d2ce24425802ffd2a3f32b4c88ed99f4992d675f47ec1f5708f03df35'),
    'crosswalk.tsv': ('5f72828e-e13b-4540-b46f-78a8107e3e23',13856,'d66ad19a0f163d7148aec66db43d2230f12edada13703c72cae6dd3074f6724d'),
}
FLAGS = ('isBRCA1Biallelic','isBRCA1Monoallelic','isBRCA2Biallelic','isBRCA2Monoallelic')
GENOME_API = 'https://grch37.rest.ensembl.org'


def fetch(url, limit):
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=30) as response:
        return response.read(limit+1)


def acquire(dest):
    dest.mkdir()
    sources = {}
    for filename, (identifier, size, digest) in FILES.items():
        url=f'https://data.mendeley.com/public-files/datasets/2mn4ctdpxp/files/{identifier}/file_downloaded'
        payload=fetch(url,size)
        if len(payload)!=size or hashlib.sha256(payload).hexdigest()!=digest:
            raise ValueError(f'Source checksum/size mismatch: {filename}')
        (dest/filename).write_bytes(payload)
        sources[filename]={'url':url, 'sha256':digest, 'bytes':size}
    return sources


def annotate_brca(source):
    data = source.copy()
    if data.index.has_duplicates:
        raise ValueError('Duplicate BRCA WGS identifiers')
    flags = data[list(FLAGS)]
    if not all(set(flags[c].dropna().unique()).issubset({0,1}) for c in FLAGS):
        raise ValueError('Unexpected BRCA flags')
    positive = (flags==1).any(axis=1)
    complete = flags.notna().all(axis=1)
    data['brca_status'] = np.select(
        [positive,complete],['documented_altered','no_reported_genetic_alteration'],
        default='unknown')
    data['biallelic'] = (flags[[FLAGS[0],FLAGS[2]]]==1).any(axis=1).where(complete)
    return data


def group_models(data):
    rows = []
    for target in ('HRDetect_probability','scarHRD_score'):
        for key, subset in [
            ('no_reported_alteration',data[data.brca_status=='no_reported_genetic_alteration']),
            ('exclude_promoter_methylation',data[(data.brca_status=='no_reported_genetic_alteration')&
                                                 (data.BRCA1promoterMet==0)]),
            ('documented_altered',data[data.brca_status=='documented_altered']),
            ('documented_biallelic',data[data.biallelic.eq(True)]),
        ]:
            for name,cov in [('unadjusted',()),('proliferation_adjusted',('proliferation_mean_z',))]:
                row=fit_model(subset.reset_index(drop=True),outcome=target,covariates=cov,label=name)[0]
                rows.append(dict(subgroup=key,**row))
        known=data[data.brca_status.isin(['documented_altered','no_reported_genetic_alteration'])].copy()
        known['brca_altered']=known.brca_status.eq('documented_altered').astype(float)
        known['score_x_BRCA']=known.candidate_mean_z*known.brca_altered
        for name,cov in [('interaction',()),('interaction_proliferation',('proliferation_mean_z',))]:
            row=fit_model(known.reset_index(drop=True),outcome=target,predictor='score_x_BRCA',
                          covariates=('candidate_mean_z','brca_altered',*cov),label=name)[0]
            rows.append(dict(subgroup='all_classified',**row))
    for row,q in zip(rows,bh([r['hc3_p'] for r in rows])):
        row['exploratory_bh']=q
    return rows


def locus_map():
    results={}
    for gene in (*CANDIDATE_GENES,'BRCA1','BRCA2'):
        payload=fetch(f'{GENOME_API}/lookup/symbol/homo_sapiens/{gene}?content-type=application/json',100_000)
        record=json.loads(payload)
        if record['assembly_name']!='GRCh37' or record['display_name']!=gene:
            raise ValueError(f'Unverified GRCh37 locus for {gene}')
        results[gene]=record
    return results


def analyze_somatic(data, calls, loci):
    if not set(calls.sample_id).issubset(set(data.index)):
        raise ValueError('Unexpected somatic sample in cohort slice')
    breaks=calls[['chr1','start1','end1','chr2','start2','end2']]
    if (breaks[['start1','start2']]<0).any().any() or (breaks.end1<=breaks.start1).any() or (breaks.end2<=breaks.start2).any():
        raise ValueError('Invalid BRASS breakpoint interval')
    # Release variant IDs are local to samples. Do not merge calls across patients.
    if calls.duplicated(['sample_id','variant_id']).any():
        raise ValueError('Repeated somatic sample/variant IDs')
    data=data.join(calls.groupby('sample_id').size().rename('sv_burden'))
    data['sv_burden']=data.sv_burden.fillna(0)
    for kind, subset in calls.groupby('class'):
        data['sv_class_'+str(kind)] = subset.groupby('sample_id').size().reindex(data.index).fillna(0)
    gene_models=[]
    for gene in CANDIDATE_GENES:
        annotation=loci[gene]
        chrom,start,end=annotation['seq_region_name'],annotation['start']-1,annotation['end']
        first=(calls.chr1==chrom)&overlap(calls.start1,calls.end1,start,end)
        second=(calls.chr2==chrom)&overlap(calls.start2,calls.end2,start,end)
        selected=calls[first|second]
        data[gene+'_breakpoint_hits']=selected.groupby('sample_id').size().reindex(data.index).fillna(0)
        column=gene+'_has_breakpoint'
        data[column]=(data[gene+'_breakpoint_hits']>0).astype(float)
        for cov in [(),('proliferation_mean_z',)]:
            n_hits=int(data[column].sum())
            r=fit_model(data.reset_index(drop=True),outcome=gene+'_z',predictor=column,covariates=cov,
                        label='adjusted' if cov else 'unadjusted')[0] if n_hits>=5 else {
                            'status':'unavailable','reason':'fewer than five carriers',
                            'model':'adjusted' if cov else 'unadjusted','hc3_p':np.nan,'N':len(data)}
            gene_models.append(dict(gene=gene,n_carriers=n_hits,**r))
    for label in ('unadjusted','adjusted'):
        family=[r for r in gene_models if r['model']==label]
        for row, q in zip(family,bh([r['hc3_p'] for r in family])):
            row['bh']=q
    data['log1p_sv_burden']=np.log1p(data.sv_burden)
    burden=[]
    for outcome in ('candidate_mean_z','HRDetect_probability','scarHRD_score'):
        for label,cov in [('unadjusted',()),('proliferation',('proliferation_mean_z',)),
                          ('proliferation_BRCA',('proliferation_mean_z','brca_altered'))]:
            burden.append(fit_model(data.reset_index(drop=True),outcome=outcome,predictor='log1p_sv_burden',covariates=cov,label=label)[0])
    for r,q in zip(burden,bh([r['hc3_p'] for r in burden])):
        r['bh']=q
    for label,cov in [('unadjusted',()),('proliferation',('proliferation_mean_z',)),
                      ('proliferation_BRCA',('proliferation_mean_z','brca_altered'))]:
        predictor='log1p_sv_burden'
        outcome='HRDetect_probability'
        complete=data[[outcome,predictor,*cov]].dropna()
        model=fit(complete[outcome],complete[[predictor,*cov]],True)
        ci=model.conf_int().loc[predictor]
        burden.append(dict(model=label+'_fractional_sensitivity',outcome=outcome,predictor=predictor,
                           N=len(complete),status='estimated',beta=model.params[predictor],
                           ci_low=ci.iloc[0],ci_high=ci.iloc[1],p=model.pvalues[predictor],
                           covariance='HC0',converged=model.converged))
    return data, gene_models, burden


def run(paths, reference):
    output=paths.output_root
    directory=output/'cache/scanb_wgs'
    manifest=acquire(directory)
    brca=annotate_brca(pd.read_excel(directory/'clinical.xlsx',sheet_name='BRCA_PALB2_RAD51C_status').set_index('Assay'))
    wgs=pd.read_excel(directory/'clinical.xlsx',sheet_name='PatientDataTable').set_index('TumorAssay')
    if wgs.index.has_duplicates or set(brca.index)!=set(wgs.index):
        raise ValueError('WGS metadata/status denominator conflict')
    mapping=pd.read_csv(directory/'crosswalk.tsv',sep='\t')
    if mapping.PD_ID.duplicated().any():
        raise ValueError('Duplicate source WGS crosswalk IDs')
    data=pd.read_csv(reference/'cache/scanb/scanb_analysis_cohort.csv').set_index('PD_ID')
    if data.index.has_duplicates:
        raise ValueError('Duplicate expression/HRD participant IDs')
    data=data.join(mapping.set_index('PD_ID')[['External_ID_rba']])
    mapping_check=data.External_ID_rba.notna() & data.External_ID_rba.dropna().map(biological_key).reindex(data.index).eq(data.RBA.map(biological_key))
    mapping_check.rename('original_crosswalk_agrees').to_csv(output/'validation/scanb_original_crosswalk.csv')
    metadata=['WGS.Tumour.Coverage','WGS.Normal.Coverage','Clinical.TreatmentType',
              'Clinical.Chemotherapy administered','Germline_Gene','Germline_MutClass']
    data=data.join(brca[list(FLAGS)+['BRCA1promoterMet','brca_status','biallelic']]).join(wgs[metadata])
    valid=mapping_check & data['WGS.Tumour.Coverage'].gt(0) & data['WGS.Normal.Coverage'].gt(0)
    data.loc[~valid,'brca_status']='unknown'
    data['biallelic']=data['biallelic'].astype('boolean').where(valid)
    pd.DataFrame(group_models(data)).to_csv(output/'tables/scanb_brca_subgroups.csv',index=False)
    loci=locus_map()
    # The study workbook specifies GRCh37 coordinates, corroborated by two BRCA loci.
    anchors=pd.read_excel(directory/'clinical.xlsx',sheet_name='HR genes screened').set_index('Gene')
    for gene in ('BRCA1','BRCA2'):
        chrom, interval=anchors.loc[gene,'BED position'].split(':')
        start, end=map(int,interval.split('-'))
        locus=loci[gene]
        if locus['seq_region_name']!=chrom or not overlap(start,end,locus['start']-1,locus['end']):
            raise ValueError('Published and GRCh37 loci conflict')
    calls=pd.read_csv(directory/'rearrangements.tsv',sep='\t',header=None,usecols=range(9),
                      names=['chr1','start1','end1','chr2','start2','end2','class','sample_id','variant_id'],
                      dtype={'chr1':str,'chr2':str})
    if len(calls)!=36274 or set(calls.sample_id)-set(wgs.index):
        raise ValueError('Published rearrangement denominator mismatch')
    exposure = wgs[[f'RS{i}' for i in range(1,7)]].sum(axis=1,min_count=6)
    event_counts = calls.groupby('sample_id').size().reindex(wgs.index,fill_value=0)
    np.testing.assert_allclose(event_counts,exposure,rtol=0,atol=1e-8)
    pd.DataFrame({'filtered_calls':event_counts,'published_RS_exposure_sum':exposure}).to_csv(
        output/'validation/scanb_wgs_rearrangement_denominator.csv')
    selected=data.loc[valid].copy()
    selected['brca_altered']=selected.brca_status.map({'documented_altered':1.0,'no_reported_genetic_alteration':0.0})
    sample, genes, burden=analyze_somatic(selected,calls[calls.sample_id.isin(selected.index)],loci)
    cols=[column for column in sample if column.endswith('_breakpoint_hits') or column.startswith('sv_class_')]
    sample[['brca_status','biallelic','BRCA1promoterMet','sv_burden',*cols]].to_csv(output/'tables/scanb_somatic_sv_per_sample.csv')
    pd.DataFrame(genes).to_csv(output/'tables/scanb_somatic_sv_cis_expression.csv',index=False)
    pd.DataFrame(burden).to_csv(output/'tables/scanb_somatic_sv_burden_models.csv',index=False)
    drivers=pd.read_csv(directory/'drivers.csv')
    genetic=drivers[drivers.Gene.isin(['BRCA1','BRCA2']) & drivers.Sample.isin(selected.index)]
    genetic.groupby(['Gene','Type']).Sample.nunique().rename('n_matched_samples').to_csv(
        output/'tables/scanb_reported_brca_driver_types.csv')
    sample['candidate_perSD']=sample.candidate_mean_z/sample.candidate_mean_z.std(ddof=0)
    clinical=[]
    for label, cohort in [('all_matched',sample),('adjuvant',sample[sample['Clinical.TreatmentType']=='Adjuvant'])]:
        for name,cov in [('unadjusted',()),('age_proliferation',('age','proliferation_mean_z'))]:
            row=cox(cohort,'IDFS','IDFSbin',label='IDFS',covariates=cov)
            clinical.append(dict(subset=label,model=name,**row))
    pd.DataFrame(clinical).to_csv(output/'tables/scanb_idfs_exploratory.csv',index=False)
    regimen=sample['Clinical.Chemotherapy administered'].fillna('').str.contains('carbo|cisplat',case=False)
    (output/'validation/scanb_wgs_provenance.json').write_text(json.dumps({
        'source':DATASET,'files':manifest,'candidate_loci':loci,'assembly':'GRCh37',
        'denominator':len(wgs),'matched_crosswalk_and_coverage':int(valid.sum()),
        'zero_call_validation':'Filtered call count agrees with summed published RS exposures for all WGS samples, including zeros.',
        'matched_status':data.brca_status.value_counts().to_dict(),
        'crosswalk_rule':'PD_ID plus agreement on biological S/m key and tumor/normal WGS coverage',
        'sv_rule':'Filtered BRASS release; two 0-based half-open breakpoint intervals; no span across breakpoints; each event counted once per affected gene',
        'platinum_regimen_matches':int(regimen.sum()),
        'treatment_limit':'IDFS is prognostic. Sparse platinum exposure; no platinum/PARP response endpoint in this analysis.',
        'dependent_endpoint_note':'HRDetect includes rearrangement features and scarHRD includes genomic scars. Associations with SV burden are descriptive and partly share genomic information.',
        'analysis_role':'Exploratory models on linked public WGS data. Negative group means no reported BRCA1/2 genetic alteration under study criteria.',
    },indent=2),encoding='utf-8')
