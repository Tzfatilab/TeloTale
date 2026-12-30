"""Post-analysis execution preserves stage flags, recovery and cancellation."""
from itertools import product
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parents[1]
from telotale.workflow.stages.post_analyzer import PostAnalyzer
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.infrastructure.configuration.snapshots import PIPELINE_CONFIG_NAME


class PostAnalysisExecutionChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.results = Path(temporary.name) / 'results with spaces'
        self.params = {'summary_only': False, 'min_read_length': 2000}
        self.defaults = {'run_nanotel_analysis': True, 'run_mapping_analysis': False,
                         'run_methylation_analysis': True, 'stop_on_error': False}
        config = Mock()
        config.config = {'paths': {'reference_names': {'human': 'Human reference'}}}
        config.get_current_organism.return_value = 'human'
        config.get_reference_path.return_value = '/references/human.fasta'
        config.get_nanotel_params.side_effect = lambda: dict(self.params)
        config.get_post_analysis_params.side_effect = lambda: dict(self.defaults)
        config.get_mapping_analysis_params.return_value = {'min_mapq': 10}
        config.get_methylation_analysis_params.return_value = {'min_coverage': 5}
        paths = Mock(trial_name='Test trial')
        paths.get_nanotel_output_dir_path.return_value = self.results / 'nanotel'
        paths.get_post_analysis_dir_path.return_value = self.results
        paths.get_reports_dir_path.return_value = self.results / 'reports'
        paths.get_mapping_output_dir_path.return_value = self.results / 'mapping'
        paths.get_methylation_output_dir_path.return_value = self.results / 'methylation'
        paths.get_results_dir_path.return_value = self.results
        paths.generate_post_analysis_config.side_effect = lambda: {
            'nanotel_analysis': {'existing': 'nanotel'},
            'mapping_analysis': {'existing': 'mapping'},
            'methylation_analysis': {'existing': 'methylation'}}
        self.context = SimpleNamespace(config_manager=config, path_manager=paths,
                                       logger=Mock(), command_executor=Mock())
        self.analyzer = PostAnalyzer(self.context)
        self.analyzer.validate_inputs = Mock(return_value=True)
        self.analyzer._collect_statistics = Mock(return_value={'completed': 7})
        self.workbook = self.results / 'nanotel_summary.xlsx'
        self.analyzer.log_complete = Mock()
        patcher = patch('telotale.storage.analysis_metadata.analysis_rows', return_value=[])
        self.analysis_rows = patcher.start()
        self.addCleanup(patcher.stop)

    def execute(self, **flags):
        return self.analyzer.execute(**flags)

    def saved_config(self):
        return json.loads((self.results / 'reports' / PIPELINE_CONFIG_NAME).read_text())

    def test_full_run_preserves_config_outputs_and_orientation_facts(self):
        self.analysis_rows.return_value = [
            ({'Barcode': 'barcode01', 'Source field': 'analyzed_read_reverse_complemented', 'Value': True}, None, None),
            ({'Barcode': 'barcode02', 'Source field': 'analyzed_read_reverse_complemented', 'Value': 1}, None, None),
            ({'Barcode': 'barcode03', 'Source field': 'other_field', 'Value': False}, None, None)]
        result = self.execute()
        self.assertTrue(result.success)
        config = self.saved_config()
        self.assertEqual(config['organism'], 'human')
        self.assertEqual(config['reference_name'], 'Human reference')
        self.assertEqual(config['mapping_analysis'], {
            'existing': 'mapping', 'min_mapq': 10, 'reference_path': '/references/human.fasta',
            'read_orientations': {'barcode01': True}})
        self.assertEqual(config['methylation_analysis'], {'existing': 'methylation', 'min_coverage': 5})
        self.assertEqual(config['nanotel_analysis']['min_read_length'], 2000)
        self.assertEqual(result.statistics, {'completed': 7})
        self.assertEqual(result.get_output('nanotel_filtered'), self.results / 'nanotel')
        self.assertEqual(result.get_output('mapping_output'), self.results / 'mapping')
        self.assertEqual(result.get_output('methylation_output'), self.results / 'methylation')
        self.assertEqual(result.get_output('reports_dir'), self.results / 'reports')
        self.assertEqual(result.get_output('post_analysis_dir'), self.results)
        self.assertIsNone(result.get_output('nanotel_summary_workbook'))
        self.context.command_executor.execute.assert_called_once()
        call = self.context.command_executor.execute.call_args
        self.assertEqual(call.kwargs, {'cwd': Path(__import__('telotale').__file__).parent, 'stream_output': True, 'event_protocol': True})
        self.assertIn('telotale.analysis.post_analysis', call.args[0])
        self.analyzer.log_complete.assert_called_once_with(result)

    def test_runtime_flags_respect_defaults_but_mapping_request_is_authoritative(self):
        self.defaults.update(run_nanotel_analysis=False, run_methylation_analysis=False)
        for filtration, mapping, methylation in product((False, True), repeat=3):
            with self.subTest(flags=(filtration, mapping, methylation)):
                result = self.execute(run_filtration=filtration, run_mapping=mapping,
                                      run_methylation=methylation)
                self.assertTrue(result.success)
                config = self.saved_config()
                self.assertFalse(config['run_nanotel_analysis'])
                self.assertEqual(config['run_mapping_analysis'], mapping)
                self.assertFalse(config['run_methylation_analysis'])
                self.assertFalse(config['stop_on_error'])
                if mapping:
                    self.assertEqual(config['mapping_analysis']['reference_path'], '/references/human.fasta')
                else:
                    self.assertNotIn('reference_path', config['mapping_analysis'])
        self.assertEqual(self.context.config_manager.get_reference_path.call_count, 4)

    def test_unverified_bam_reference_is_not_forwarded_to_modkit_or_reports(self):
        result = self.execute(alignment_reference_verified=False)
        self.assertTrue(result.success, result.error)
        config = self.saved_config()
        self.assertFalse(config['mapping_analysis']['reference_verified'])
        self.assertIsNone(config['mapping_analysis']['reference_path'])
        self.assertTrue(config['run_mapping_analysis'])
        self.assertTrue(config['run_methylation_analysis'])
        self.context.config_manager.get_reference_path.assert_not_called()

    def test_refiltering_marker_enables_flat_output(self):
        marker = self.results / 'reports/post_analysis_source.json'
        marker.parent.mkdir(parents=True)
        marker.write_text('{}')
        self.assertTrue(self.execute(run_mapping=False, run_methylation=False).success)
        self.assertTrue(self.saved_config()['nanotel_analysis']['flat_output'])

    def test_summary_collects_counts_without_publishing_presentation(self):
        self.params['summary_only'] = True
        events = []
        self.context.command_executor.execute.side_effect = lambda *args, **kwargs: events.append('analysis')
        self.analyzer._collect_statistics.side_effect = lambda: events.append('counts') or {'completed': 7}
        result = self.execute(run_mapping=False, run_methylation=False)
        self.assertEqual(events, ['analysis', 'counts'])
        self.assertTrue(result.success)
        self.assertIsNone(result.get_output('nanotel_summary_workbook'))

    def test_summary_does_not_export_when_filtration_is_not_enabled(self):
        self.params['summary_only'] = True
        self.assertTrue(self.execute(run_filtration=False).success)



    def test_cancellation_propagates_from_validation_execution_counts_and_export(self):
        self.params['summary_only'] = True
        for operation in (self.analyzer.validate_inputs, self.context.command_executor.execute,
                          self.analyzer._collect_statistics):
            with self.subTest(operation=operation):
                operation.side_effect = WorkflowCancelled()
                with self.assertRaises(WorkflowCancelled):
                    self.execute(run_mapping=False, run_methylation=False)
                operation.side_effect = None
        self.analyzer.log_complete.assert_not_called()

    def test_validation_failure_in_full_mode_does_not_run_or_export(self):
        self.analyzer.validate_inputs.return_value = False
        result = self.execute()
        self.assertFalse(result.success)
        self.assertEqual(result.error, 'Post-analysis prerequisite validation failed')
        self.context.command_executor.execute.assert_not_called()
        self.analyzer.log_complete.assert_called_once_with(result)

    def test_mapping_validation_failure_is_returned_for_application_recovery(self):
        self.params['summary_only'] = True
        self.analyzer.validate_inputs.return_value = False
        result = self.execute()
        self.assertFalse(result.success)
        self.assertEqual(result.get_statistic('failure_phase'), 'validation')
        self.context.command_executor.execute.assert_not_called()

    def test_filtration_validation_failure_does_not_publish_or_run(self):
        self.params['summary_only'] = True
        self.analyzer.validate_inputs.return_value = False
        result = self.execute(run_mapping=False, run_methylation=False)
        self.assertFalse(result.success)
        self.context.command_executor.execute.assert_not_called()

    def test_execution_failure_is_scientific_in_both_presentation_modes(self):
        self.context.command_executor.execute.side_effect = RuntimeError('analysis command failed')
        for summary in (False, True):
            with self.subTest(summary=summary):
                self.params['summary_only'] = summary
                result = self.execute(run_mapping=False, run_methylation=False)
                self.assertFalse(result.success)
                self.assertEqual(result.error, 'Post-analysis failed: analysis command failed')
                self.assertEqual(result.get_statistic('failure_phase'), 'execution')
        self.analyzer._collect_statistics.assert_not_called()

    def test_configuration_failure_is_reported_without_starting_a_command(self):
        self.context.config_manager.get_nanotel_params.side_effect = [
            {'summary_only': False}, {'summary_only': True}]
        self.context.config_manager.get_reference_path.side_effect = ValueError('reference missing')
        result = self.execute()
        self.assertFalse(result.success)
        self.assertEqual(result.error, 'Post-analysis failed: reference missing')
        self.assertEqual(result.get_statistic('failure_phase'), 'execution')
        self.context.command_executor.execute.assert_not_called()


if __name__ == '__main__':
    unittest.main()
