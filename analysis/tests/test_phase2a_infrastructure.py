import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from src.phase2a import DESTINATIONS, RunPaths, inspect


class RunSafetyTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.parent = Path(temporary.name).resolve()
        self.project = self.parent/'scaffold/project'
        self.project.mkdir(parents=True)
        (self.project/'outputs/v2').mkdir(parents=True)
        (self.project/'requirements.txt').write_text('synthetic-test-package==1.0\n')
        self.dataset = self.parent/'dataset'
        self.metabric = self.parent/'results/metabric_extracted/brca_metabric'

    def paths(self, run_id='phase2a-v2'):
        return RunPaths.resolve(self.project, run_id, self.dataset, self.metabric)

    def test_protected_and_traversal_destinations(self):
        for name in ('v2', 'phase2a-v1', '../results', 'phase2a-v2/../../data'):
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.paths(name)

    def test_new_run_and_existing_root(self):
        paths = self.paths()
        paths.claim()
        sentinel = paths.output_root/'tables/tcga/test.csv'
        sentinel.write_text('saved')
        with self.assertRaises(FileExistsError):
            self.paths()
        with self.assertRaises(FileExistsError):
            paths.claim()
        self.assertEqual(sentinel.read_text(), 'saved')
        for directory in DESTINATIONS:
            self.assertTrue((paths.output_root/directory).is_dir())
        self.assertTrue(paths.cache_root.is_relative_to(paths.output_root))
        self.assertTrue(paths.log_root.is_relative_to(paths.output_root))

    def test_missing_input_dry_run(self):
        paths = self.paths()
        report = inspect(paths)
        self.assertEqual(report['inputs']['tcga_clinical']['status'], 'missing')
        self.assertFalse(report['ready'])
        self.assertFalse(paths.output_root.exists())

    def test_external_files_require_declared_paths(self):
        with self.assertRaises(ValueError):
            RunPaths.resolve(self.project, 'phase2a-v2', self.parent/'other', self.metabric)

    def test_hard_link_to_protected_file_is_blocked(self):
        paths = self.paths()
        paths.claim()
        source = self.project/'outputs/v2/scientific.csv'
        source.write_text('unchanged')
        alias = paths.output_root/'alias.csv'
        try:
            os.link(source, alias)
        except OSError as error:
            self.skipTest(str(error))
        self.check_guard(paths, source, alias)
        self.assertEqual(source.read_text(), 'unchanged')

    def test_symlink_cannot_redirect_run(self):
        target = self.project/'outputs/v2'
        alias = self.project/'outputs/phase2a-v2'
        try:
            alias.symlink_to(target, target_is_directory=True)
        except OSError as error:
            if os.name != 'nt':
                self.skipTest(str(error))
            result = subprocess.run(
                ['cmd', '/c', 'mklink', '/J', str(alias), str(target)],
                capture_output=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
        try:
            with self.assertRaisesRegex(ValueError, 'reparse|Link'):
                self.paths()
        finally:
            if alias.is_symlink():
                alias.unlink()
            else:
                alias.rmdir()

    def check_guard(self, paths, *targets):
        # An audit hook lasts for the process. Keep it out of the test runner.
        code = """
import sys
from pathlib import Path
from src.phase2a import write_guard
root = Path(sys.argv[1])
sys.addaudithook(write_guard(root))
for target in sys.argv[2:]:
    try:
        Path(target).write_text('attempted overwrite')
    except (PermissionError, ValueError):
        continue
    raise AssertionError(target)
for directory in ('tables/tcga', 'tables/scanb', 'tables/metabric', 'figures/tcga',
                  'figures/scanb', 'cache/scanb', 'validation/technical_docs',
                  'logs', 'results'):
    (root/directory/'synthetic').write_text('isolated')
"""
        result = subprocess.run(
            [sys.executable, '-B', '-c', code, str(paths.output_root), *map(str, targets)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(list(paths.output_root.rglob('synthetic'))), 9)

    def test_runner_dispatches_only_the_three_isolated_entry_points(self):
        paths = self.paths()
        code = """
import json
from pathlib import Path
import sys
from types import ModuleType

from src.phase2a import RunPaths, execute

root, dataset, metabric = map(Path, sys.argv[1:])
paths = RunPaths.resolve(root, 'phase2a-v2', dataset, metabric)

def fake(stage):
    def run(context=paths, *, paths=context_placeholder):
        config = context if paths is context_placeholder else paths
        assert config.output_root == output_root
        (config.output_root/'tables'/stage/'dispatched').write_text(stage)
    return run

context_placeholder = object()
output_root = paths.output_root
for module, function, stage in (
    ('stage2', 'run', 'tcga'), ('stage4', 'run', 'scanb'),
    ('stage3_patient', 'metabric', 'metabric'),
):
    stub = ModuleType('src.' + module)
    setattr(stub, function, fake(stage))
    sys.modules[stub.__name__] = stub

execute(paths, {'synthetic': True})
"""
        result = subprocess.run(
            [sys.executable, '-B', '-c', code, *map(str, (self.project, self.dataset, self.metabric))],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        status = paths.output_root/'results/run_status.jsonl'
        self.assertEqual(
            [json.loads(line)['stage'] for line in status.read_text().splitlines()],
            ['TCGA', 'SCAN-B', 'METABRIC'],
        )
        self.assertEqual(len(list(paths.output_root.glob('tables/*/dispatched'))), 3)

    def test_write_guard_blocks_legacy_and_external_paths(self):
        paths = self.paths()
        paths.claim()
        historical = self.project/'outputs/v2/scientific.csv'
        historical.write_text('unchanged')
        self.dataset.mkdir()
        raw = self.dataset/'raw.tsv'
        raw.write_text('untouched')
        self.check_guard(paths, historical, raw, paths.output_root/'../../v2/scientific.csv',
                         self.project/'scanb_geo_samples.json', self.project/'docs/legacy.md')
        self.assertEqual(historical.read_text(), 'unchanged')
        self.assertEqual(raw.read_text(), 'untouched')


if __name__ == '__main__':
    unittest.main()
