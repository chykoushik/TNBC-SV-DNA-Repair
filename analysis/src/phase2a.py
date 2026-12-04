"""Preflight and isolated entry points for the three Phase 2A reproductions."""

import argparse
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import platform
import re
import stat
import sys
import traceback

from .config import PROJECT_ROOT


LOCAL_INPUTS = {
    'tcga_cohort': 'outputs/v2/cohort/tcga_tnbc_patients.csv',
    'tcga_predictors': 'outputs/v2/predictors/candidate_signature.csv',
    'tcga_parameters': 'outputs/v2/predictors/standardization_parameters.json',
    'tcga_rna_manifest': 'outputs/v2/expression/expression_sample_manifest.csv',
    'tcga_rna': 'outputs/v2/expression/tcga_tnbc_expression.tsv.gz',
    'tcga_hrd': 'data/external/tcga_hrd/TCGA.HRD_withSampleID.txt',
    'tcga_aneuploidy': 'data/external/tcga_aneuploidy/ABSOLUTE_scores.tsv',
    'tcga_fga': 'data/external/tcga_fga/seg_based_scores.tsv',
    'tcga_absolute': 'data/external/tcga_absolute/TCGA_mastercalls.abs_tables_JSedit.fixed.txt',
    'scanb_protected_tcga': 'outputs/v2/stage2/primary_hrd_model.csv',
    'scanb_protected_config': 'src/config.py',
    'scanb_hrd': 'data/13058_2026_2325_MOESM2_ESM.xlsx',
    'scanb_supplement': 'data/13058_2026_2325_MOESM3_ESM.xlsx',
    'scanb_expression': 'data/GSE96058_gene_expression.csv.gz',
    'scanb_soft': 'data/GSE96058_family.soft.gz',
    'scanb_geo_cache': 'scanb_geo_samples.json',
}

DESTINATIONS = (
    'tables/tcga', 'tables/scanb', 'tables/metabric',
    'figures/tcga', 'figures/scanb', 'results',
    'cache/scanb', 'cache/matplotlib', 'cache/xdg', 'cache/tmp',
    'logs', 'validation/technical_docs',
)


def canonical_path(path):
    """Reject links, junctions, and lexical traversal before accessing a path."""
    if '..' in path.parts or not path.is_absolute():
        raise ValueError(f'Expected absolute path without traversal: {path}')
    for entry in (path, *path.parents):
        try:
            info = entry.lstat()
        except FileNotFoundError:
            continue
        if stat.S_ISLNK(info.st_mode) or getattr(info, 'st_file_attributes', 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
            raise ValueError(f'Link or reparse point is not allowed: {entry}')
    return path.resolve()


@dataclass(frozen=True)
class RunPaths:
    project_root: Path
    input_root: Path
    output_root: Path
    cache_root: Path
    log_root: Path
    inputs: dict

    @classmethod
    def resolve(cls, project_root, run_id, dataset_dir, metabric_dir):
        if not re.fullmatch(r'phase2a-v(?:[2-9]|[1-9][0-9]+)', run_id):
            raise ValueError('Use a fresh version identifier such as phase2a-v2')
        project = canonical_path(project_root)
        outputs = canonical_path(project/'outputs')
        output = canonical_path(outputs/run_id)
        if output.exists():
            raise FileExistsError(f'Run directory is occupied: {output}. Select a fresh version identifier.')
        input_root = project.parent.parent
        declared = {
            'dataset_dir': input_root/'dataset',
            'metabric_dir': input_root/'results/metabric_extracted/brca_metabric',
        }
        for label, supplied in [('dataset_dir', dataset_dir), ('metabric_dir', metabric_dir)]:
            if canonical_path(supplied) != canonical_path(declared[label]):
                raise ValueError(f'Only the declared external {label} may be authorized: {declared[label]}')
        inputs = {name: project/path for name, path in LOCAL_INPUTS.items()}
        inputs.update(
            tcga_clinical=declared['dataset_dir']/'BRCA_clinicalMatrix.tsv.gz',
            metabric_clinical=declared['dataset_dir']/'brca_metabric_clinical_data.tsv',
            metabric_expression=declared['metabric_dir']/'data_mrna_illumina_microarray.txt',
            metabric_cna=declared['metabric_dir']/'data_cna.txt',
        )
        inputs = {name: canonical_path(path) for name, path in inputs.items()}
        return cls(project, input_root, output, output/'cache', output/'logs', inputs)

    def claim(self):
        # Atomic claim. Even an empty pre-existing directory is occupied.
        canonical_path(self.output_root)
        self.output_root.mkdir()
        for directory in DESTINATIONS:
            (self.output_root/directory).mkdir(parents=True, exist_ok=True)


def inspect(paths):
    requirements = paths.project_root/'requirements.txt'
    packages = {}
    for line in requirements.read_text(encoding='utf-8').splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        name, required = line.split('==', 1)
        try:
            installed = version(name)
        except PackageNotFoundError:
            installed = None
        packages[name] = {'required': required, 'installed': installed}
    inputs = {}
    for name, path in paths.inputs.items():
        entry = {'path': str(path), 'required': name != 'scanb_geo_cache'}
        try:
            with path.open('rb') as stream:
                stream.read(1)
            entry.update(status='readable', bytes=path.stat().st_size)
        except FileNotFoundError:
            entry['status'] = 'missing'
        except OSError as error:
            entry.update(status='inaccessible', error=str(error))
        inputs[name] = entry
    actual_python = platform.python_version()
    environment_ok = actual_python == '3.11.11' and all(
        item['required'] == item['installed'] for item in packages.values()
    )
    return {
        'project_root': str(paths.project_root),
        'input_root': str(paths.input_root),
        'output_root': str(paths.output_root),
        'cache_root': str(paths.cache_root),
        'log_root': str(paths.log_root),
        'inputs': inputs,
        'outputs': [str(paths.output_root/directory) for directory in DESTINATIONS],
        'python': {'required': '3.11.11', 'installed': actual_python},
        'packages': packages,
        'environment_ok': environment_ok,
        'ready': environment_ok and all(
            not entry['required'] or entry['status'] == 'readable' for entry in inputs.values()
        ),
        'write_scope': 'Phase 2A runner only. Legacy commands are outside this mode.',
        'runtime_limit': 'Audit guard covers Python filesystem events. Native extensions and OS permissions are outside the guard.',
    }


def write_guard(root):
    """Reject Python-level file mutations outside the claimed run."""
    def check(target, dir_fd=None):
        if isinstance(target, int) or dir_fd not in (None, -1):
            raise PermissionError('Write via an unresolved file descriptor is blocked')
        path = canonical_path(Path(os.path.abspath(os.fsdecode(target))))
        if not path.is_relative_to(root):
            raise PermissionError(f'Write outside isolated run is blocked: {path}')
        if path.is_file() and path.stat().st_nlink > 1:
            raise PermissionError(f'Hard-linked write target is blocked: {path}')

    def audit(event, args):
        if event == 'open':
            target, _, flags = args
            if flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND):
                check(target)
        elif event in ('os.mkdir', 'os.remove', 'os.rmdir', 'os.chmod'):
            check(args[0], args[-1])
        elif event == 'os.rename':
            check(args[0], args[2])
            check(args[1], args[3])
        elif event in ('os.utime', 'os.truncate', 'os.chown'):
            check(args[0], args[-1] if event != 'os.truncate' else None)
        elif event in ('os.symlink', 'os.link', 'subprocess.Popen', 'os.system', 'os.exec'):
            raise PermissionError(f'Isolated run blocks {event}')

    return audit


def execute(paths, report, reference=None, mode='run'):
    paths.claim()
    sys.dont_write_bytecode = True
    os.environ.update(
        MPLCONFIGDIR=str(paths.cache_root/'matplotlib'),
        XDG_CACHE_HOME=str(paths.cache_root/'xdg'),
        TMPDIR=str(paths.cache_root/'tmp'),
        TMP=str(paths.cache_root/'tmp'),
        TEMP=str(paths.cache_root/'tmp'),
    )
    sys.addaudithook(write_guard(paths.output_root))
    with (paths.output_root/'validation/preflight.json').open('x', encoding='utf-8') as stream:
        json.dump(report, stream, indent=2)
    # Import model dependencies only after the write guard and cache configuration.
    with (paths.log_root/'execution.log').open('x', encoding='utf-8') as stream:
        with redirect_stdout(stream), redirect_stderr(stream):
            try:
                if reference is not None:
                    if mode == 'single-cell-check':
                        from .phase2a_extend import single_cell_check as run
                    elif mode == 'additional-validation':
                        from .phase2a_extend import additional_validation as run
                    elif mode == 'finish':
                        from .phase2a_extend import finish as run
                    elif mode == 'extend':
                        from .phase2a_extend import run
                    else:
                        from .phase2a_validate import run
                    run(paths, reference)
                    return

                from . import stage2, stage4
                from .stage3_patient import metabric

                with (paths.output_root/'results/run_status.jsonl').open('x', encoding='utf-8') as status:
                    for name, run in [
                        ('TCGA', lambda: stage2.run(paths)),
                        ('SCAN-B', lambda: stage4.run(paths)),
                        ('METABRIC', lambda: metabric(paths.project_root, paths=paths)),
                    ]:
                        run()
                        status.write(json.dumps({'stage': name, 'status': 'completed'}) + '\n')
                        status.flush()
            except Exception:
                traceback.print_exc()
                raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('preflight', 'run', 'validate', 'extend', 'finish', 'additional-validation', 'single-cell-check'))
    parser.add_argument('--run-id', default='phase2a-v2')
    parser.add_argument('--reference-run-id', default='phase2a-v2')
    parser.add_argument('--dataset-dir', type=Path, required=True)
    parser.add_argument('--metabric-dir', type=Path, required=True)
    args = parser.parse_args()
    try:
        paths = RunPaths.resolve(PROJECT_ROOT, args.run_id, args.dataset_dir, args.metabric_dir)
        report = inspect(paths)
        print(json.dumps(report, indent=2))
        if not report['ready']:
            return 2
        if args.mode == 'run':
            execute(paths, report)
        elif args.mode in {'validate', 'extend', 'finish', 'additional-validation', 'single-cell-check'}:
            if not re.fullmatch(r'phase2a-v(?:[2-9]|[1-9][0-9]+)', args.reference_run_id):
                raise ValueError('Invalid reproduction reference identifier')
            reference = canonical_path(paths.project_root/'outputs'/args.reference_run_id)
            status = canonical_path(reference/'results/run_status.jsonl')
            completed = {entry['stage'] for entry in map(json.loads, status.read_text().splitlines())
                         if entry['status'] == 'completed'}
            if completed != {'TCGA', 'SCAN-B', 'METABRIC'}:
                raise ValueError('Reference reproduction is incomplete')
            execute(paths, report, reference=reference, mode=args.mode)
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
