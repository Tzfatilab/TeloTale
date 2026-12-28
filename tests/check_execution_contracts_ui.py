"""Equivalent GUI/CLI requests and shared outcome presentation."""
import json
import os
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
from PySide6.QtWidgets import QApplication
from telotale.ui.app_window import AppWindow
from telotale.ui.workers.worker_thread import WorkerThread
from telotale.application.models import RunRequest, RunResult, RunMode, RunOperation, RunStatus
from telotale.application.run_options import OutputPolicy
from telotale.application.cli_requests import from_arguments
from telotale.application.request_preparation import configure_request
from telotale.application.options import apply_run_options
from telotale.infrastructure.configuration.config import ConfigManager


class ExecutionContractUiChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def test_real_gui_and_cli_yield_equivalent_execution_settings(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            window = AppWindow(settings_path=root/'profiles.json')
            try:
                window.selected_workflows = {'nanotel'}
                window._select_input('fastq')
                window.non_pod5_trim_status = 'trimmed'
                window.read_length.setText('100')
                window.max_telomere_start.setText('50')
                window.min_density_threshold.setText('75')
                window.short_telomere_threshold.setText('2000')
                window.allow_mismatch.setChecked(True)
                window.summary_only.setChecked(False)
                window.nanotel_mapping.setChecked(False)
                window.chromosome_mapping.setChecked(False)
                window.output_input['edit'].setText(str(root/'outputs'))
                inputs = dict(pod5='', fastq=str(root/'reads'), bam='', project='')
                # CLI inherits the profile; use the same explicit None TVR intent
                # as the form, rather than comparing different detection choices.
                config = window.settings_store.snapshot()
                config['nanotel']['tvr_patterns'] = []
                for organism in config.get('organism_specific', {}).values():
                    organism.setdefault('nanotel', {})['tvr_patterns'] = []
                with patch.object(window.settings_store, 'snapshot', return_value=config):
                    gui = window._build_request(inputs, dict(do_basecalling=False, do_nanotel=True))
                config_path = root/'config.json'
                config_path.write_text(json.dumps(gui.config_data), encoding='utf-8')
                args = SimpleNamespace(config=str(config_path), input=inputs['fastq'], organism=gui.organism,
                    trim_status='trimmed', mapping=False, trial_name='trial', output_dir=str(root/'outputs'),
                    min_read_length=100, max_telomere_start=50, min_density=.75,
                    short_telomere_threshold_bp=2000, summary_only=False)
                cli = from_arguments(args, RunOperation.READS)
                self.assertEqual(gui.mode, cli.mode)
                self.assertEqual(gui.operation, cli.operation)
                self.assertEqual(gui.inputs, cli.inputs)
                self.assertEqual(gui.stages, cli.stages)
                self.assertEqual(gui.filtering.overrides(), cli.filtering.overrides())
                self.assertEqual(gui.reports, cli.reports)
                self.assertEqual(gui.state.trim_status, cli.state.trim_status)
                effective = []
                for request in (gui, cli):
                    manager = ConfigManager(config_data=request.config_data)
                    if request.organism:
                        manager.set_organism(request.organism)
                    configure_request(SimpleNamespace(config_manager=manager, logger=SimpleNamespace(info=lambda message: None)),
                                      request, apply_options=apply_run_options)
                    effective.append(manager.get_nanotel_params())
                self.assertEqual(effective[0], effective[1])
                self.assertEqual(gui.output.policy, OutputPolicy.TIMESTAMPED)
                self.assertEqual(cli.output.policy, OutputPolicy.NAMED)
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_gui_exposes_only_new_analysis_inputs_and_steps(self):
        with tempfile.TemporaryDirectory() as folder:
            window = AppWindow(settings_path=Path(folder)/'profiles.json')
            try:
                self.assertEqual(set(window.cards), {'pod5', 'bam', 'fastq'})
                self.assertEqual(set(window.workflow_cards), {'basecalling', 'nanotel'})
                for key in ('project', 'nanotel'):
                    with self.assertRaises(ValueError):
                        window._select_input(key)
                with self.assertRaises(ValueError):
                    window._toggle_workflow('post_analysis')
                self.assertFalse(hasattr(window, 'rebuild_reports_only'))
                self.assertFalse(hasattr(window, '_load_post_analysis_source'))
                for kind in ('pod5', 'bam', 'fastq'):
                    window._select_input(kind)
                    window.input_path.setText('input')
                    window.selected_workflows = {'basecalling', 'nanotel'} if kind == 'pod5' else {'nanotel'}
                    inputs = window._get_selected_inputs()
                    self.assertEqual(set(inputs), {'pod5', 'bam', 'fastq'})
                    request = window._build_request(inputs, window._build_workflow_flags(inputs))
                    self.assertEqual(request.mode, RunMode.NEW)
                    self.assertEqual(request.inputs.path, 'input')
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_remaining_cards_fill_rows_and_wrap_at_narrow_width(self):
        from telotale.ui.widgets.selection_widgets import SelectionGrid
        with tempfile.TemporaryDirectory() as folder:
            window = AppWindow(settings_path=Path(folder)/'profiles.json')
            try:
                grids = window.findChildren(SelectionGrid)
                inputs = next(grid for grid in grids if grid.maximum_columns == 3)
                steps = next(grid for grid in grids if grid.maximum_columns == 2)
                for grid, count in ((inputs, 3), (steps, 2)):
                    grid.resize(1200, grid.height())
                    grid._reflow()
                    grid.grid.activate()
                    self.assertEqual(grid.columns, count)
                    self.assertEqual(grid.grid.count(), count)
                    widths = [card.width() for card in grid.cards]
                    self.assertLessEqual(max(widths)-min(widths), 1)
                    grid.resize(300, grid.height())
                    grid._reflow()
                    self.assertEqual(grid.columns, 1)
                    self.assertEqual(grid.grid.count(), count)
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_input_transitions_never_select_hidden_prerequisites(self):
        with tempfile.TemporaryDirectory() as folder:
            window = AppWindow(settings_path=Path(folder)/'profiles.json')
            try:
                self.assertEqual(window.selected_workflows, set())
                self.assertTrue(window.workflow_cards['basecalling'].isEnabled())
                self.assertFalse(window.workflow_cards['nanotel'].isEnabled())
                window._toggle_workflow('nanotel')
                self.assertEqual(window.selected_workflows, set())
                window._toggle_workflow('basecalling')
                self.assertTrue(window.workflow_cards['nanotel'].isEnabled())
                self.assertEqual(window.selected_workflows, {'basecalling'})
                window._toggle_workflow('nanotel')
                window._toggle_workflow('basecalling')
                self.assertEqual(window.selected_workflows, set())
                for kind in ('bam', 'fastq'):
                    window._select_input(kind)
                    self.assertFalse(window.workflow_cards['basecalling'].isEnabled())
                    window._toggle_workflow('basecalling')
                    self.assertNotIn('basecalling', window.selected_workflows)
                    self.assertTrue(window.workflow_cards['nanotel'].isEnabled())
                window._toggle_workflow('nanotel')
                window.read_length.setText('100')
                window._select_input('pod5')
                self.assertEqual(window.selected_workflows, set())
                self.assertEqual(window.read_length.text(), '100')
                self.assertFalse(window.nanotel_options_card.isEnabled())
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_inactive_dorado_choices_cannot_enable_mapping_or_methylation(self):
        with tempfile.TemporaryDirectory() as folder:
            window = AppWindow(settings_path=Path(folder)/'profiles.json')
            try:
                window._toggle_workflow('basecalling')
                window._set_methylation(window.cpg_option)
                self.assertTrue(window.chromosome_mapping.isChecked())
                for kind in ('fastq', 'bam'):
                    window._select_input(kind)
                    if 'nanotel' not in window.selected_workflows:
                        window._toggle_workflow('nanotel')
                    window.input_path.setText('reads')
                    window.output_input['edit'].setText(folder)
                    inputs = window._get_selected_inputs()
                    request = window._build_request(inputs, window._build_workflow_flags(inputs))
                    self.assertFalse(request.stages.methylation)
                    self.assertFalse(request.stages.align_during_basecalling)
                    self.assertFalse(window.basecalling_options_card.isEnabled())
                    self.assertEqual(request.config_data['basecalling'], window.settings_store.snapshot()['basecalling'])
                window._select_input('pod5')
                window._toggle_workflow('basecalling')
                window._toggle_workflow('nanotel')
                inputs = window._get_selected_inputs()
                request = window._build_request(inputs, window._build_workflow_flags(inputs))
                self.assertTrue(request.stages.methylation)
                self.assertTrue(request.stages.align_during_basecalling)
                self.assertEqual(request.config_data['basecalling']['modified_bases'], '5mCG')
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_basecalling_ignores_inactive_nanotel_parameters_and_preserves_profile(self):
        with tempfile.TemporaryDirectory() as folder:
            window = AppWindow(settings_path=Path(folder)/'profiles.json')
            try:
                window._toggle_workflow('basecalling')
                window.input_path.setText('signals')
                window.output_input['edit'].setText(folder)
                window.read_length.setText('invalid')
                window.min_density_threshold.setText('invalid')
                window.nanotel_mapping.setChecked(True)
                window.summary_only.setChecked(True)
                inputs = window._get_selected_inputs()
                request = window._build_request(inputs, window._build_workflow_flags(inputs))
                self.assertEqual(request.operation, RunOperation.BASECALL)
                self.assertFalse(request.stages.mapping)
                self.assertEqual(request.filtering.overrides(), {})
                self.assertIsNone(request.detection)
                self.assertEqual(request.reports.value, 'inherit')
                manager = ConfigManager(config_data=request.config_data)
                before = manager.get_nanotel_params().copy()
                configure_request(SimpleNamespace(config_manager=manager, logger=SimpleNamespace(info=lambda message: None)), request, apply_options=apply_run_options)
                # Existing trimming normalization still sets start/edge metadata.
                after = manager.get_nanotel_params()
                for key, value in before.items():
                    if key not in ('max_telomere_start', 'max_edge_distance', 'input_trim_status'):
                        self.assertEqual(after[key], value, key)
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_invalid_combinations_and_empty_paths_are_rejected_before_preparation(self):
        with tempfile.TemporaryDirectory() as folder:
            window = AppWindow(settings_path=Path(folder)/'profiles.json')
            try:
                window.input_path.setText('input')
                window.output_input['edit'].setText(folder)
                for kind, selected in (('pod5', {'nanotel'}), ('bam', {'basecalling'}), ('fastq', {'basecalling', 'nanotel'})):
                    window._select_input(kind)
                    window.selected_workflows = selected
                    inputs = window._get_selected_inputs()
                    with self.assertRaises(ValueError):
                        window._build_request(inputs, window._build_workflow_flags(inputs))
                window._select_input('fastq')
                window.selected_workflows = {'nanotel'}
                window.output_input['edit'].clear()
                inputs = window._get_selected_inputs()
                with self.assertRaisesRegex(ValueError, 'output directory'):
                    window._build_request(inputs, window._build_workflow_flags(inputs))
                window.output_input['edit'].setText(folder)
                window.input_path.clear()
                inputs = window._get_selected_inputs()
                with self.assertRaisesRegex(ValueError, 'input directory'):
                    window._build_request(inputs, window._build_workflow_flags(inputs))
            finally:
                window.close()
                window.deleteLater()
                self.app.processEvents()

    def test_worker_presents_shared_cancellation_and_error_without_retranslation(self):
        for result in (RunResult(130, 'Cancelled by user', status=RunStatus.CANCELLED),
                       RunResult(1, 'disk full', error_type='OSError', error_details='preserved traceback')):
            with self.subTest(status=result.status):
                worker = WorkerThread(RunRequest())
                done, logs = [], []
                worker.done.connect(lambda success, message: done.append((success, message)))
                worker.log.connect(logs.append)
                with patch('telotale.ui.workers.worker_thread.execute_run', return_value=result):
                    worker.run()
                self.assertEqual(done, [(result.success, result.message)])
                if result.error_details:
                    self.assertIn(result.error_details, logs)
                worker.deleteLater()

    def test_worker_does_not_replace_committed_success_when_stop_arrives_late(self):
        worker = WorkerThread(RunRequest())
        done = []
        worker.done.connect(lambda success, message: done.append((success, message)))
        def execute(*args, **kwargs):
            worker.stop()
            return RunResult(0, 'committed')
        with patch('telotale.ui.workers.worker_thread.execute_run', side_effect=execute):
            worker.run()
        self.assertEqual(done, [(True, 'committed')])
        worker.deleteLater()


if __name__ == '__main__':
    unittest.main()
