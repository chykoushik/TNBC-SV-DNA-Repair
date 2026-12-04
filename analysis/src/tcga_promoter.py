"""Matched TCGA promoter methylation and mutation-call inventory."""
import gzip
import json
from collections import defaultdict

import numpy as np
import pandas as pd

from .config import CANDIDATE_GENES
from .phase2a import canonical_path
from .statistics import bh, fit_model
from .utils import sha256


def promoter_associations(paths, reference, population_run):
    root = canonical_path(paths.input_root/'dataset')
    matrix = canonical_path(root/'TCGA.BRCA.sampleMap_HumanMethylation450.gz')
    annotation = canonical_path(root/'HM450_hg38_probes.tsv.gz')
    loci = json.loads((population_run/'validation/population_sv_ensembl.json').read_text())['records']
    genes = (*CANDIDATE_GENES,'BRCA1','BRCA2')
    promoters = defaultdict(list)
    for gene in genes:
        record = loci[gene]
        start = record['start'] if record['strand']==1 else record['end']
        tss0 = start-1
        promoters['chr'+record['seq_region_name']].append((gene,max(0,tss0-2000),tss0+2001))
    ann = pd.read_csv(annotation,sep='\t',usecols=['CpG_chrm','CpG_beg','CpG_end','probeID','MASK_general'])
    ann = ann[ann.MASK_general.astype(str).str.upper().eq('FALSE') & ~ann.probeID.duplicated(keep=False)]
    probe_list = []
    for chrom, windows in promoters.items():
        same = ann[ann.CpG_chrm==chrom]
        for gene,left,right in windows:
            hits = same[(same.CpG_beg<right)&(same.CpG_end>left)]
            for row in hits.to_dict('records'):
                probe_list.append(dict(gene=gene,promoter_start=left,promoter_end=right,**row))
    probes = pd.DataFrame(probe_list)
    keep = set(probes.probeID)
    tcga = pd.read_csv(reference/'tables/tcga/analysis_cohort.csv')
    if tcga.clinical_sample_id.duplicated().any():
        raise ValueError('Duplicate clinical primary sample IDs')
    samples = set(tcga.clinical_sample_id)
    values = {}
    with gzip.open(matrix,'rt',encoding='utf-8') as stream:
        header = next(stream).rstrip('\r\n').split('\t')
        if len(set(header)) != len(header):
            raise ValueError('Duplicate methylation sample identifiers')
        selected = [(index, sample) for index,sample in enumerate(header) if sample in samples]
        for line in stream:
            probe = line.partition('\t')[0]
            if probe not in keep:
                continue
            if probe in values:
                raise ValueError(f'Duplicate methylation probe: {probe}')
            parts = line.rstrip('\r\n').split('\t')
            values[probe] = [parts[index] for index,_ in selected]
    beta = pd.DataFrame(values,index=[sample for _,sample in selected]).apply(pd.to_numeric,errors='coerce')
    if ((beta<0)|(beta>1)).any().any():
        raise ValueError('Methylation beta outside [0,1]')
    probes['matrix_available']=probes.probeID.isin(beta.columns)
    probes['matrix_nonmissing_fraction']=probes.probeID.map(beta.notna().mean())
    probes.to_csv(paths.output_root/'tables/tcga_promoter_probes.csv',index=False)
    rows=[]
    for rule in ('complete_all','coverage_80pct_sensitivity'):
        family = []
        for gene in genes:
            eligible = (probes.gene==gene)&probes.matrix_available
            if rule == 'coverage_80pct_sensitivity':
                eligible &= probes.matrix_nonmissing_fraction.ge(.8)
            matched = probes.loc[eligible,'probeID'].tolist()
            if not matched:
                values = pd.Series(np.nan,index=beta.index)
            elif rule == 'complete_all':
                values = beta[matched].mean(axis=1,skipna=False)
            else:
                group = beta[matched]
                values = group.mean(axis=1).where(group.notna().mean(axis=1).ge(.8))
            merged = tcga.assign(promoter_beta=tcga.clinical_sample_id.map(values))
            row=fit_model(merged,outcome=gene+'_expr_z',predictor='promoter_beta',
                          covariates=('purity','proliferation'),label='TCGA_cis_promoter_beta')[0]
            family.append(dict(gene=gene,coverage_rule=rule,n_probes=len(matched),**row))
        for row,q in zip(family,bh([r['hc3_p'] for r in family])):
            row['bh']=q
        rows.extend(family)
    pd.DataFrame(rows).to_csv(paths.output_root/'tables/tcga_promoter_expression.csv',index=False)

    mc3=canonical_path(root/'mc3_BRCA_mc3.txt.gz')
    calls=pd.read_csv(mc3,sep='\t',usecols=['sample','gene','effect'])
    calls=calls[calls['sample'].isin(samples)]
    brca=calls[calls.gene.isin(['BRCA1','BRCA2'])]
    brca.groupby(['gene','effect'])['sample'].nunique().rename('n_sample_ids').to_csv(
        paths.output_root/'tables/tcga_brca_observed_call_inventory.csv')
    (paths.output_root/'validation/tcga_methylation_provenance.json').write_text(json.dumps({
        'sources':{str(path):sha256(path) for path in (matrix, annotation, mc3)},
        'loci_source':str(population_run/'validation/population_sv_ensembl.json'),
        'rule':'GRCh38 strand-specific gene TSS +/- 2kb; half-open overlaps; MASK_general false, unique probe IDs, equal mean requiring all retained probes. Named sensitivity retains probes observed in >=80% of matched samples and requires >=80% probe completeness per sample.',
        'matching':'Exact TCGA clinical primary-tumor sample ID.',
        'methylation_sample_matches':len(beta),
        'mc3_sample_ids_with_observed_calls':int(calls['sample'].nunique()),
        'mutation_limit':'MC3 file contains observed calls. A missing BRCA1/2 call cannot establish coverage or a definitive genetic negative.',
    },indent=2),encoding='utf-8')
