"""Export paired conventional and HC3 multiplicity corrections by model family."""
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from .statistics import bh


def tcga_families(candidate, canonical):
    return {
        'candidate_single': candidate,
        'canonical_single': [r for r in canonical if r['model'] == 'Canonical single gene'],
        'candidate_beyond_canonical': [r for r in canonical if r['model'].startswith('Candidate beyond')],
    }


def correction_table(families):
    tables = []
    for family, rows in families.items():
        frame = pd.DataFrame(rows)
        if frame.duplicated(['gene', 'model', 'outcome']).any():
            raise ValueError(f'Duplicate result keys in {family}')
        archived = frame.get('conventional_bh', frame.get('fdr'))
        frame = frame[['gene', 'model', 'outcome', 'N', 'status', 'beta', 'p',
                       'hc3_p', 'hc3_ci_low', 'hc3_ci_high']].copy()
        frame.insert(0, 'cohort', 'TCGA-BRCA')
        frame['family'] = family
        frame['family_size'] = len(frame)
        for raw, adjusted in [('p', 'conventional_bh'), ('hc3_p', 'hc3_bh')]:
            values = frame[raw].to_numpy(dtype=float)
            valid = np.isfinite(values)
            corrected = bh(values)
            if valid.any():
                independent = multipletests(values[valid], method='fdr_bh')[1]
                np.testing.assert_allclose(corrected[valid], independent, rtol=1e-13, atol=0)
                if np.any(corrected[valid] < values[valid]):
                    raise ValueError(f'Adjusted P below input P in {family}')
            frame[adjusted] = corrected
            frame[f'{adjusted}_tested_n'] = valid.sum()
            frame[f'{adjusted}_status'] = np.where(
                ~valid, 'unavailable', np.where(corrected < .05, 'q<0.05', 'q>=0.05'))
        if archived is not None:
            np.testing.assert_allclose(archived, frame['conventional_bh'], rtol=1e-12, atol=1e-15)
        frame['original_conventional_bh'] = frame['conventional_bh']
        frame['reporting_p_hc3'] = frame['hc3_p']
        frame['reporting_bh_hc3'] = frame['hc3_bh']
        frame['model_formula'] = frame.apply(
            lambda r: f"{r.outcome} ~ candidate_mean_z + {r.gene}_expr_z"
            if r.model.startswith('Candidate beyond')
            else f"{r.outcome} ~ {r.gene}_expr_z", axis=1)
        tables.append(frame.rename(columns={'p': 'conventional_p'}))
    return pd.concat(tables, ignore_index=True)


def annotate_tcga_gene_results(candidate, canonical):
    """Write paired inference into Stage 2 result rows at the point of calculation."""
    families = tcga_families(candidate, canonical)
    table = correction_table(families).set_index(['gene', 'model', 'outcome'])
    for rows in families.values():
        for row in rows:
            result = table.loc[(row['gene'], row['model'], row['outcome'])]
            for key in ('family', 'family_size', 'conventional_bh', 'hc3_bh',
                        'conventional_bh_tested_n', 'hc3_bh_tested_n'):
                row[key] = result[key]
            row['fdr'] = row['hc3_bh']
    return table.reset_index()


def export_tcga(directory, candidate, canonical, *, excel=False):
    tables = correction_table(tcga_families(candidate, canonical))
    for family, table in tables.groupby('family', sort=False):
        table.to_csv(directory/f'bh_{family}.csv', index=False, mode='x')
        if excel:
            export_excel(directory/f'bh_{family}.xlsx', table)
    return tables


def export_excel(path, table):
    """Write the same static Python results as the CSV, using the pinned Excel dependency."""
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = 'Gene results'
    sheet.append(table.columns.tolist())
    for row in table.itertuples(index=False, name=None):
        sheet.append([None if pd.isna(value) else value for value in row])
    sheet.freeze_panes = 'C2'
    sheet.auto_filter.ref = sheet.dimensions
    for index, column in enumerate(table.columns, start=1):
        letter = get_column_letter(index)
        sheet.column_dimensions[letter].width = min(65, max(15, len(column)+3,
            max(len(str(value)) for value in table[column]) + 2 if table[column].dtype == 'object' else 0))
        cell = sheet.cell(1,index)
        cell.fill = PatternFill('solid',fgColor='17365D')
        cell.font = Font(color='FFFFFF',bold=True)
        cell.alignment = Alignment(wrap_text=True,vertical='center')
        if column in {'hc3_p','conventional_p','conventional_bh','hc3_bh',
                      'original_conventional_bh','reporting_p_hc3','reporting_bh_hc3'}:
            for i in range(2,sheet.max_row+1):
                sheet.cell(i,index).number_format = '0.000000E+00'
    sheet.row_dimensions[1].height = 30
    with path.open('xb') as stream:
        workbook.save(stream)
