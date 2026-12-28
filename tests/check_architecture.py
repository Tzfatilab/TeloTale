"""Dependency boundaries, event protocol and shared style invariants."""
import ast
import json
from pathlib import Path
import subprocess
import sys
import unittest
from telotale.application.events import PipelineEvent, EventKind, encode_event, decode_event
from telotale.infrastructure.configuration.design import design_tokens, qt_style, scientific_theme
from telotale.infrastructure.resources import package_root, resource_root


class ArchitectureChecks(unittest.TestCase):
    def test_headless_execution_import_does_not_initialize_qt(self):
        command = [sys.executable, '-c', "import sys; from telotale.application.execution import run; assert not any(name.startswith('PySide6') for name in sys.modules)"]
        process = subprocess.run(command, cwd=resource_root(), capture_output=True, text=True)
        self.assertEqual(process.returncode, 0, process.stderr)

    def test_non_ui_code_has_no_qt_or_ui_dependency(self):
        for path in package_root().rglob('*.py'):
            if path.is_relative_to(package_root() / 'ui') or path == package_root() / '__main__.py':
                continue
            for node in ast.walk(ast.parse(path.read_text(encoding='utf-8'))):
                if isinstance(node, ast.ImportFrom):
                    self.assertFalse((node.module or '').startswith(('PySide6', 'telotale.ui')), str(path))
                elif isinstance(node, ast.Import):
                    self.assertFalse(any(alias.name.startswith(('PySide6', 'telotale.ui')) for alias in node.names), str(path))

    def test_production_imports_never_mutate_sys_path(self):
        for path in package_root().rglob('*.py'):
            self.assertNotIn('sys.path.insert', path.read_text(encoding='utf-8'), str(path))

    def test_event_protocol_preserves_counts_and_unicode(self):
        event = PipelineEvent(EventKind.PROGRESS, stage='mapping-filtering', message='barcode01', completed=2, total=3, unit='barcodes')
        self.assertEqual(decode_event(encode_event(event)), event)
        self.assertEqual(event.percent, 66)
        self.assertIsNone(decode_event('ordinary log text'))
        with self.assertRaises((ValueError, TypeError)):
            decode_event('@@TELOTALE_EVENT@@{"kind":"invalid"}')

    def test_event_protocol_rejects_malformed_counts(self):
        for payload in ('[]', '{}', '{"kind":"progress","total":"3"}',
                        '{"kind":"progress","completed":true}',
                        '{"kind":"progress","completed":-1}',
                        '{"kind":"progress","stage":[]}'):
            with self.subTest(payload=payload), self.assertRaises((ValueError, TypeError)):
                decode_event('@@TELOTALE_EVENT@@' + payload)

    def test_task_progress_retains_known_chunk_total(self):
        from telotale.workflow.stages.nanotel import NanoTelProcessor
        event = PipelineEvent(EventKind.PROGRESS, stage='NanoTel analysis', completed=1, unit='chunks')
        contextual = NanoTelProcessor._task_event(event, {'barcode': 'barcode01', 'total_chunks': 2})
        self.assertEqual(contextual.percent, 50)
        self.assertIn('barcode01', contextual.message)

    def test_interface_tokens_preserve_colors_and_scientific_palette(self):
        tokens = design_tokens()
        for role, color in tokens['interface'].items():
            self.assertEqual(qt_style('@'+role+'@'), color)
        original = json.loads((package_root() / 'reports/assets/visualization_theme.json').read_text())
        self.assertEqual(scientific_theme(), original)

    def test_methylation_viewer_finds_shared_assets_after_package_move(self):
        from telotale.analysis.post_analysis.methylation_plots import write_interactive_plot
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / 'viewer.html'
            write_interactive_plot([], output)
            document = output.read_text(encoding='utf-8')
            self.assertIn('Save PNG', document)
            self.assertIn('Save interactive HTML', document)

    def test_scientific_post_analysis_never_publishes_reports(self):
        from telotale.workflow.stages import post_analyzer
        tree=ast.parse(Path(post_analyzer.__file__).read_text())
        names={node.name for node in ast.walk(tree) if isinstance(node,ast.FunctionDef)}
        self.assertNotIn('_create_nanotel_summary_workbook', names)
        self.assertNotIn('_export_summary_workbook', names)


class ExecutionOwnershipChecks(unittest.TestCase):
    """Guard execution ownership in addition to the whole-package layer rules.

    These source checks complement behavioral request/alignment regressions;
    they do not claim to detect arbitrary semantic duplication.
    """

    @classmethod
    def setUpClass(cls):
        cls.trees = {
            path.relative_to(package_root()).as_posix(): ast.parse(
                path.read_text(encoding='utf-8-sig'))
            for path in package_root().rglob('*.py')
        }

    @staticmethod
    def calls_to(tree, module, symbol):
        """Locate imported calls, including aliases and function-local imports."""
        bindings = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                for alias in node.names:
                    if node.module == module and alias.name == symbol:
                        bindings.add(alias.asname or alias.name)
                    elif (node.module or '') + '.' + alias.name == module:
                        bindings.add((alias.asname or alias.name) + '.' + symbol)
            elif isinstance(node, ast.Import):
                for alias in node.names:
                    if alias.name == module:
                        bindings.add((alias.asname or module) + '.' + symbol)
        return [node for node in ast.walk(tree) if isinstance(node, ast.Call)
                and ast.unparse(node.func) in bindings]

    def test_gui_and_cli_call_the_shared_outcome_service(self):
        for path in ('cli.py', 'ui/workers/worker_thread.py'):
            with self.subTest(path=path):
                self.assertTrue(self.calls_to(self.trees[path],
                    'telotale.application.execution', 'run_outcome'), path)
                self.assertFalse(self.calls_to(self.trees[path],
                    'telotale.application.execution', 'run'), path)

    def test_only_application_coordinators_construct_the_stage_engine(self):
        callers = {path for path, tree in self.trees.items() if self.calls_to(
            tree, 'telotale.application.orchestrator', 'WorkflowOperator')}
        self.assertEqual(callers, {'application/execution.py', 'application/refilter.py'})
        definitions = {path for path, tree in self.trees.items()
                       for node in ast.walk(tree)
                       if isinstance(node, ast.ClassDef) and node.name == 'WorkflowOperator'}
        self.assertEqual(definitions, {'application/orchestrator.py'})

    def test_alignment_planning_has_one_authority_and_known_stage_adapters(self):
        definitions = {path for path, tree in self.trees.items()
                       for node in ast.walk(tree)
                       if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
                       and node.name == 'plan_alignment'}
        self.assertEqual(definitions, {'workflow/alignment_policy.py'})
        callers = {path for path, tree in self.trees.items() if self.calls_to(
            tree, 'telotale.workflow.alignment_policy', 'plan_alignment')}
        self.assertEqual(callers, {'workflow/stages/aligner.py', 'workflow/stages/project_sources.py'})

    def test_frontends_do_not_import_application_orchestration_implementations(self):
        from tests.dependency_graph import graph
        _, edges, _ = graph(package_root())
        forbidden = {'telotale.application.orchestrator', 'telotale.application.planning',
                     'telotale.application.refilter'}
        violations = [(source, target) for source, targets in edges.items()
                      if source == 'telotale.cli' or source.startswith('telotale.ui.')
                      for target in targets if target in forbidden]
        self.assertEqual(violations, [])

    @staticmethod
    def hidden_imports(tree):
        """Allow literal external dependency probes, never hidden internal edges."""
        importers = {'__import__'}
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module == 'importlib':
                importers.update(alias.asname or alias.name for alias in node.names
                                 if alias.name == 'import_module')
        violations = []
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            dynamic = (isinstance(node.func, ast.Name) and node.func.id in importers
                       or isinstance(node.func, ast.Attribute) and node.func.attr == 'import_module')
            if dynamic:
                target = node.args[0] if node.args else None
                if (not isinstance(target, ast.Constant) or not isinstance(target.value, str)
                        or target.value.startswith(('telotale', '.'))):
                    violations.append(node.lineno)
        return violations

    def test_production_imports_remain_statically_visible(self):
        # PDF support uses a literal external dependency probe. Internal imports
        # stay static so graph checks see them, including optional/lazy edges.
        violations = [(path, line) for path, tree in self.trees.items()
                      for line in self.hidden_imports(tree)]
        self.assertEqual(violations, [])

    def test_import_guard_distinguishes_external_probes_and_hidden_dependencies(self):
        external = ast.parse('from importlib import import_module as load\nload("reportlab.platypus")')
        self.assertEqual(self.hidden_imports(external), [])
        for target in ('"telotale.ui.main"', '".main"', 'module_name'):
            with self.subTest(target=target):
                tree = ast.parse('from importlib import import_module as load\nload(' + target + ')')
                self.assertEqual(self.hidden_imports(tree), [2])

    def test_call_guard_recognizes_aliases_and_nested_imports(self):
        tree = ast.parse(
            'from telotale.application.execution import run_outcome as execute\n'
            'def later():\n'
            '    from telotale.application import execution as service\n'
            '    return service.run_outcome(None), execute(None)\n')
        self.assertEqual(len(self.calls_to(tree,
            'telotale.application.execution', 'run_outcome')), 2)
        unrelated = ast.parse('def run_outcome(request): return request\nrun_outcome(None)')
        self.assertEqual(self.calls_to(unrelated,
            'telotale.application.execution', 'run_outcome'), [])


if __name__ == '__main__':
    unittest.main()
