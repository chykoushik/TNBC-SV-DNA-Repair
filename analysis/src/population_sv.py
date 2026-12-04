"""Descriptive GRCh38 population SV overlaps. No tumor-level inference."""
from collections import Counter, defaultdict
import gzip
import json
from urllib.request import urlopen

import pandas as pd

from .config import CANDIDATE_GENES, COMPARISON_GENES
from .utils import sha256

ENSEMBL = 'https://rest.ensembl.org'
CATALOGS = {
    'gnomAD_v4.1': 'gnomad.v4.1.sv.sites.bed.gz',
    'HGSVC2': 'variants_freeze4_sv_insdel_alt.vcf.gz',
}


def lookup(endpoint):
    with urlopen(f'{ENSEMBL}/{endpoint}?content-type=application/json', timeout=20) as response:
        return json.loads(response.read(100_000))


def overlap(start, end, locus_start, locus_end):
    return (start < locus_end) & (locus_start < end)


def vcf_description(chrom, position, ref, alt, kind, length, end=None):
    """VCF POS is one-based; sequence alleles share a left anchor."""
    position = int(position)
    if kind == 'INS':
        return [(chrom, position, position+1)]
    if kind == 'DEL' and not alt.startswith('<'):
        shared = 0
        for left, right in zip(ref, alt):
            if left != right:
                break
            shared += 1
        start = position-1+shared
        return [(chrom, start, start+abs(length))]
    if end is not None and kind in {'DEL','DUP','INV','CNV'}:
        return [(chrom, position, int(end))]
    return []


def bed_records(path, chromosomes, counters):
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        columns = next(stream).rstrip('\r\n').split('\t')
        index = {name:columns.index(name) for name in ['#chrom','start','end','name','svtype','SVLEN','FILTER']}
        for line in stream:
            fields = line.rstrip('\r\n').split('\t', max(index.values())+1)
            counters['records'] += 1
            get = lambda key: fields[index[key]]
            if get('FILTER') != 'PASS':
                counters['nonpass'] += 1
                continue
            kind = get('svtype')
            if kind not in {'DEL','DUP','INV','CNV','INS'}:
                counters[f'excluded_class_{kind}'] += 1
                continue
            chrom = get('#chrom').removeprefix('chr')
            if chrom not in chromosomes:
                continue
            start, end = int(get('start')), int(get('end'))
            raw_length = get('SVLEN')
            try:
                length = abs(int(raw_length))
            except ValueError:
                if kind == 'INS':
                    counters['insertion_missing_unambiguous_svlen'] += 1
                    continue
                length = end-start
                counters['length_from_bed_span'] += 1
            if length < 50:
                counters['below_50bp'] += 1
                continue
            if kind == 'INS':
                end = start+1
            if end <= start:
                counters['invalid_interval'] += 1
                continue
            yield (get('name'),), kind, [(chrom,start,end)]


def vcf_records(path, chromosomes, counters):
    reference = None
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            if line.startswith('##reference='):
                reference = line.strip()
            if line.startswith('#CHROM') and (reference is None or 'hg38' not in reference):
                raise ValueError('HGSVC2 VCF does not declare hg38')
            if line.startswith('#'):
                continue
            chrom, pos, _, ref, alt, _, flags, info, _ = line.split('\t', 8)
            counters['records'] += 1
            if flags not in {'PASS','.'}:
                counters['nonpass'] += 1
                continue
            chrom = chrom.removeprefix('chr')
            if chrom not in chromosomes:
                continue
            metadata = dict(field.split('=',1) for field in info.split(';') if '=' in field)
            alts = alt.split(',')
            kinds = metadata.get('SVTYPE','').split(',')
            lengths = metadata.get('SVLEN','').split(',')
            if len(alts) != len(kinds) or len(alts) != len(lengths):
                counters['unresolved_multiallelic'] += 1
                continue
            for allele, kind, size in zip(alts,kinds,lengths):
                try:
                    length = abs(int(size))
                except ValueError:
                    counters['missing_svlen'] += 1
                    continue
                if length < 50:
                    counters['below_50bp'] += 1
                    continue
                segments = vcf_description(chrom,pos,ref,allele,kind,length,metadata.get('END'))
                if not segments:
                    counters[f'excluded_class_{kind}'] += 1
                    continue
                yield (chrom,pos,ref,allele), kind, segments


def run(output, dataset):
    genes = tuple(dict.fromkeys((*CANDIDATE_GENES,*COMPARISON_GENES,'MLH3')))
    raw = {gene:lookup(f'lookup/symbol/homo_sapiens/{gene}') for gene in genes}
    loci = defaultdict(list)
    for gene, annotation in raw.items():
        if annotation['assembly_name'] != 'GRCh38' or annotation['display_name'] != gene:
            raise ValueError(f'Unverified assembly or identity for {gene}')
        loci[annotation['seq_region_name']].append((gene, annotation['start']-1, annotation['end']))
    (output/'validation/population_sv_ensembl.json').write_text(
        json.dumps({'server':ENSEMBL, 'release':lookup('info/data'),'records':raw},indent=2),
        encoding='utf-8',
    )
    legacy_text = (output.parent.parent/'notebook2_sv_gips.ipynb').read_text(encoding='utf-8')
    import re
    legacy = dict((gene,(chrom,int(start),int(end))) for gene,chrom,start,end in re.findall(
        r"'(\w+)':\{'chr':'(\w+)','start':(\d+),'end':(\d+)\}", legacy_text))
    locus_rows = []
    for chrom, items in loci.items():
        for gene, start, end in items:
            legacy_chrom, legacy_start, legacy_end = legacy.get(gene,(None,None,None))
            locus_rows.append(dict(gene=gene, chrom=chrom, start_0based=start, stop_exclusive=end,
                                   length_bp=end-start, ensembl_id=raw[gene]['id'],
                                   legacy_chrom=legacy_chrom, legacy_start=legacy_start, legacy_end=legacy_end))
    pd.DataFrame(locus_rows).to_csv(output/'tables/population_sv_loci.csv',index=False)
    all_rows, provenance = [], {}
    for catalog, parser in [('gnomAD_v4.1',bed_records), ('HGSVC2',vcf_records)]:
        path = dataset/CATALOGS[catalog]
        hit_map = defaultdict(set)
        counters = Counter()
        for key, kind, intervals in parser(path,set(loci),counters):
            for chrom,start,end in intervals:
                for gene,left,right in loci[chrom]:
                    if overlap(start,end,left,right):
                        hit_map[(gene,kind)].add(key)
        for locus in locus_rows:
            gene = locus['gene']
            classes = ('DEL','DUP','INV','CNV','INS') if catalog=='gnomAD_v4.1' else ('DEL','INS')
            for kind in classes:
                count = len(hit_map[(gene,kind)])
                all_rows.append(dict(catalog=catalog, gene=gene, variant_class=kind,
                                     n_unique=count, length_bp=locus['length_bp'],
                                     sites_per_kb=count*1000/locus['length_bp']))
        provenance[catalog] = {'path':str(path), 'sha256':sha256(path), 'counters':dict(counters)}
    pd.DataFrame(all_rows).to_csv(output/'tables/population_sv_descriptive.csv',index=False)
    (output/'validation/population_sv_parameters.json').write_text(json.dumps({
        'sources':provenance, 'assembly':'GRCh38', 'window_bp':0, 'size_min_bp':50,
        'overlap':'0-based half-open gene body; insertions use one breakpoint position',
        'deduplication':'gnomAD site ID per gene/class; HGSVC chromosome/POS/REF/ALT per gene/class',
        'filter':'gnomAD PASS, HGSVC PASS or unfiltered dot. Breakends, translocations and complex events excluded; no spanning them.',
        'length':'Prefer absolute SVLEN; gnomAD non-insertion falls back to BED span where SVLEN cannot be parsed.',
        'interpretation':'Population catalog site density, with source-specific ascertainment. No tumor SV inference.',
    },indent=2),encoding='utf-8')
