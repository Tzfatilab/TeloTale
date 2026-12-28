"""Architectural layer boundaries, acyclic imports and independent module loading."""
import ast
from concurrent.futures import ThreadPoolExecutor
import importlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from telotale.infrastructure.resources import package_root
from tests.dependency_graph import graph, components


# Configuration/resource adapters are reusable interfaces. Only the application
# composes scientific execution and final reports. Native analysis figures keep
# their established export API but cannot import the report presentation package.
ALLOWED_LAYERS = {
    'contracts': set(),
    'infrastructure': {'contracts'},
    'storage': {'contracts', 'infrastructure'},
    'analysis': {'contracts', 'infrastructure', 'storage'},
    'reports': {'contracts', 'infrastructure', 'storage', 'analysis'},
    'workflow': {'contracts', 'infrastructure', 'storage', 'analysis'},
    'application': {'contracts', 'infrastructure', 'storage', 'analysis', 'workflow', 'reports'},
    'ui': {'contracts', 'infrastructure', 'application', 'storage'},
    'cli': {'application', 'infrastructure'},
    '__main__': {'ui'},
}


class DependencyBoundaryChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.modules, cls.edges, cls.locations = graph(package_root())

    def test_package_has_no_circular_import_groups(self):
        self.assertEqual(components(self.edges), [])

    def test_all_layer_edges_follow_explicit_rules(self):
        violations = []
        for source, targets in self.edges.items():
            for target in targets:
                first, second = source.split('.')[1:2], target.split('.')[1:2]
                if first != second and second and second[0] not in ALLOWED_LAYERS.get(first[0], set()):
                    violations.append((source, target, self.locations[source, target]))
        self.assertEqual(violations, [])

    def test_ui_has_no_direct_storage_dependencies(self):
        targets = {target for source, targets in self.edges.items()
                   if source.startswith('telotale.ui.') for target in targets
                   if target.startswith('telotale.storage.')}
        self.assertEqual(targets, set())

    def test_internal_import_paths_resolve_without_hidden_fallbacks(self):
        known = set(self.modules)
        for name in list(known):
            parts = name.split('.')
            known.update('.'.join(parts[:i]) for i in range(1, len(parts)))
        for source, path in self.modules.items():
            package = source if path.name == '__init__.py' else source.rpartition('.')[0]
            for node in ast.walk(ast.parse(path.read_text(encoding='utf-8-sig'))):
                targets = []
                if isinstance(node, ast.Import):
                    targets = [alias.name for alias in node.names]
                elif isinstance(node, ast.ImportFrom):
                    if node.level:
                        prefix = package.split('.')
                        targets = ['.'.join(prefix[:len(prefix)-node.level+1]
                                            + ([node.module] if node.module else []))]
                    else:
                        targets = [node.module or '']
                for target in targets:
                    if target.startswith('telotale'):
                        self.assertIn(target, known, (source, node.lineno, target))

    def test_existing_public_facades_export_the_same_objects(self):
        pairs = [
            ('application.events', 'contracts.events', ['PipelineEvent', 'EventKind', 'encode_event', 'decode_event']),
            ('application.stages', 'contracts.stages', ['ProcessorBase', 'ProcessorResult', 'WorkflowContext']),
            ('analysis.validation', 'contracts.analysis_settings', ['validate_nanotel_settings', 'validate_tvr_patterns', 'parse_tvr_patterns', 'tvr_pattern_warnings']),
            ('reports.shared.report_identity', 'storage.output_paths', ['dashboard_filename', 'report_workbook_candidates']),
            ('reports.exports.workbook_io', 'storage.workbooks', ['save_cancellable', 'close_streaming_workbook', 'configure_sheet_scratch']),
            ('reports.shared.visualization', 'infrastructure.configuration.visualization', ['visualization_theme', 'semantic_color', 'browser_visualization_runtime']),
            ('reports.exports.kaplan_meier', 'analysis.nanotel.km_statistics', ['write_km_run_statistics']),
            ('analysis.nanotel.nanotel', 'analysis.r_format', ['r_char', '_r_scientific']),
            ('analysis.post_analysis.methylation', 'analysis.post_analysis.methylation_data', ['prepare_interactive_data', '_json_safe', 'INTERACTIVE_COLUMNS']),
            ('storage.source_archive', 'storage.archive_entries', ['ArchivedSource', 'archive_members']),
            ('storage.saved_sources', 'storage.archive_entries', ['ArchivedDetail']),
            ('storage.archive', 'storage.archive_entries', ['member_path']),
            ('storage.source_tables', 'storage.source_schema', ['table_name']),
            ('reports.reads.density', 'reports.shared.matching_settings', ['mismatch_enabled', 'tvr_enabled']),
            ('reports.shared.repeat_categories', 'reports.shared.matching_settings', ['displayed_methods', 'measurement_method']),
            ('reports.shared.short_telomeres', 'reports.shared.matching_settings', ['short_cutoff_bp']),
            ('reports.shared.measurement_statistics', 'reports.shared.populations', ['population_reads']),
        ]
        for old, new, names in pairs:
            previous, current = importlib.import_module('telotale.' + old), importlib.import_module('telotale.' + new)
            for name in names:
                self.assertIs(getattr(previous, name), getattr(current, name), (old, new, name))

    def test_public_dashboard_facade_still_delegates_publication(self):
        from unittest.mock import patch
        from telotale.reports.all_barcodes import generate_run_report
        sink = lambda message: None
        with patch('telotale.reports.all_barcodes.publish_run_report', return_value='complete.html') as publish:
            self.assertEqual(generate_run_report('results', 'nanotel', sink), 'complete.html')
        publish.assert_called_once_with('results', 'nanotel', progress=sink)

    def test_every_module_imports_in_its_own_interpreter_outside_repository(self):
        env = dict(os.environ, QT_QPA_PLATFORM='offscreen')
        command = 'import importlib,sys; importlib.import_module(sys.argv[1])'
        with tempfile.TemporaryDirectory(prefix='telotale-import-boundaries-') as directory:
            def check(name):
                try:
                    result = subprocess.run([sys.executable, '-c', command, name],
                                            cwd=directory, env=env, capture_output=True,
                                            text=True, timeout=60)
                    return (name, result.returncode, result.stdout[-2000:], result.stderr[-4000:])
                except subprocess.TimeoutExpired:
                    return (name, 'timeout', '', 'Independent import exceeded 60 seconds')
            with ThreadPoolExecutor(max_workers=3) as pool:
                failures = [result for result in pool.map(check, sorted(self.modules)) if result[1] != 0]
        self.assertEqual(failures, [])
        print(f'Independent imports: {len(self.modules)} fresh interpreters passed', flush=True)

    def test_graph_detects_relative_and_nested_import_cycles(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / 'telotale'
            root.mkdir()
            (root / '__init__.py').write_text('')
            (root / 'first.py').write_text('def later():\n    from . import second\n')
            (root / 'second.py').write_text('from telotale.first import later\n')
            _, edges, _ = graph(root)
        self.assertEqual(components(edges), [['telotale.first', 'telotale.second']])

    def test_graph_includes_literal_dynamic_imports(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / 'telotale'
            root.mkdir()
            (root / '__init__.py').write_text('')
            (root / 'first.py').write_text('import importlib\ndef load():\n    return importlib.import_module("telotale.second")\n')
            (root / 'second.py').write_text('')
            _, edges, _ = graph(root)
        self.assertIn('telotale.second', edges['telotale.first'])


if __name__ == '__main__':
    unittest.main()
