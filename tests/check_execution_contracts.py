"""Grouped immutable requests and adapter-independent execution outcomes."""
from dataclasses import FrozenInstanceError, fields, replace
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import Mock, patch

from telotale.application.models import RunRequest, RunResult, RunMode, RunOperation, RunStatus
from telotale.application.run_options import (ConfigurationSnapshot, RunInputs, RunOutput, OutputPolicy,
    InputState, FilteringOptions, DetectionOptions, StageSelection, ReportMode)
from telotale.application.request_preparation import configure_request, execution_flags, validate_request
from telotale.application import execution
from telotale.application.cli_requests import from_arguments
from telotale.application.options import apply_run_options
from telotale.contracts.events import EventKind
from telotale.infrastructure.configuration.config import ConfigManager
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class ExecutionContractChecks(unittest.TestCase):
    def test_removed_reanalyze_requests_are_rejected_without_changing_remaining_modes(self):
        for old in ('reanalyze', 'reanalyse', 'reanalysis'):
            with self.subTest(mode=old), self.assertRaisesRegex(ValueError, 'no longer supported.*refilter or reports'):
                RunRequest(mode=old)
        self.assertEqual({mode.value for mode in RunMode}, {'new', 'refilter', 'reports'})

    def test_cli_reanalyze_alias_uses_canonical_refilter_request(self):
        from telotale import cli
        with patch('sys.argv', ['telotale', 'reanalyze', 'old-project']), \
             patch.object(cli, 'execute_run', return_value=RunResult(0, 'completed')) as execute:
            with self.assertRaises(SystemExit) as stopped:
                cli.main()
            self.assertEqual(stopped.exception.code, 0)
        request = execute.call_args.args[0]
        self.assertEqual(request.mode, RunMode.REFILTER)
        self.assertEqual(request.inputs, RunInputs('old-project', 'project'))

    def test_canonical_fields_have_no_adapter_flags_or_duplicated_stage_selection(self):
        self.assertEqual([item.name for item in fields(RunRequest)], [
            'mode', 'operation', 'inputs', 'output', 'organism', 'configuration',
            'stages', 'filtering', 'detection', 'reports', 'state'])

    def test_legacy_form_keywords_translate_to_equivalent_grouped_request(self):
        old = RunRequest(do_nanotel=True, fastq_path='reads', output_dir='out', organism='human',
            read_length='100', min_density_threshold='0', non_pod5_trim_status='trimmed',
            allow_mismatch=True, config_data={'nanotel': {'workers': 2}})
        new = RunRequest(operation=RunOperation.READS, inputs=RunInputs('reads'), output=RunOutput('out'),
            organism='human', configuration={'nanotel': {'workers': 2}},
            filtering=FilteringOptions(min_read_length=100, density_threshold=0),
            detection=DetectionOptions(allow_mismatch=True), reports=ReportMode.FULL,
            state=InputState('trimmed'))
        self.assertEqual(old, new)

    def test_configuration_is_recursively_immutable_and_owned(self):
        original = {'nanotel': {'tvr_patterns': ['AACCGC'], 'min_read_length': 100}}
        request = RunRequest(configuration=original)
        original['nanotel']['tvr_patterns'].append('CCCTAAG')
        with self.assertRaises(TypeError):
            request.configuration.values['nanotel']['min_read_length'] = 2000
        with self.assertRaises(AttributeError):
            request.configuration.values['nanotel']['tvr_patterns'].append('AAAAA')
        mutable = request.config_data
        mutable['nanotel']['min_read_length'] = 9000
        self.assertEqual(request.config_data['nanotel'], {'tvr_patterns': ['AACCGC'], 'min_read_length': 100})

    def test_inspected_state_replacement_preserves_intent_and_snapshot(self):
        request = RunRequest(operation=RunOperation.READS, configuration={'nanotel': {}})
        prepared = replace(request, state=InputState('trimmed', True, True))
        self.assertEqual(request.state, InputState())
        self.assertEqual(prepared.state.trim_status, 'trimmed')
        self.assertIs(prepared.configuration, request.configuration)
        with self.assertRaises(FrozenInstanceError):
            prepared.stages.mapping = True

    def test_mutable_tvr_selection_is_captured(self):
        modes = ['manual', 'tsq1']
        detection = DetectionOptions(tvr_mode=modes)
        modes.clear()
        self.assertEqual(detection.tvr_mode, ('manual', 'tsq1'))

    def test_zero_overrides_are_not_treated_as_absent(self):
        self.assertEqual(FilteringOptions(min_read_length=0, density_threshold=0).overrides(),
                         {'min_read_length': 0, 'density_threshold': 0.0})
        self.assertEqual(FilteringOptions().overrides(), {})

    def test_invalid_override_rejected_before_context_or_files(self):
        request = RunRequest(filtering=FilteringOptions(min_read_length=-1))
        with patch.object(execution, '_execute_new_request') as execute:
            result = execution.run_outcome(request)
        execute.assert_not_called()
        self.assertEqual(result.status, RunStatus.FAILED)
        self.assertEqual(result.error_type, 'ValueError')
        self.assertIn('min_read_length', result.error_details)

    def test_fractional_lengths_booleans_and_nonfinite_overrides_are_rejected(self):
        for options in (dict(min_read_length=1.5), dict(min_read_length=True),
                        dict(density_threshold=True), dict(density_threshold=float('nan'))):
            with self.subTest(options=options), self.assertRaises(ValueError):
                validate_request(RunRequest(filtering=FilteringOptions(**options)))

    def test_reports_only_ignores_dormant_invalid_analysis_controls(self):
        request = RunRequest(mode=RunMode.REPORTS, inputs=RunInputs('saved', 'project'),
                             filtering=FilteringOptions(min_read_length=-1))
        with patch('telotale.reports.publication.rebuild_reports', return_value=Path('report.html')), \
             patch.object(execution, 'WorkflowOperator', side_effect=AssertionError('No analysis')):
            result = execution.run_outcome(request)
        self.assertTrue(result.success)
        self.assertTrue(result.reports_succeeded)
        self.assertIsNone(result.analysis_succeeded)

    def test_legacy_reports_ignores_unparseable_dormant_filter_text(self):
        request = RunRequest(mode=RunMode.REPORTS, project_path='saved', read_length='invalid')
        self.assertEqual(request.filtering.overrides(), {})
        validate_request(request)

    def test_configured_and_explicit_calls_share_one_new_executor(self):
        self.assertIs(execution._execute_new_request, execution._execute_configured_request)

    def context(self):
        config = ConfigManager()
        config.set_organism('human')
        config.update_nanotel_params({'min_read_length': 2000, 'max_mismatch': 1, 'tvr_patterns': ['AACCGC']})
        return SimpleNamespace(config_manager=config, logger=Mock())

    def test_absent_detection_keeps_config_and_explicit_filter_override_wins(self):
        context = self.context()
        request = RunRequest(state=InputState('trimmed'), filtering=FilteringOptions(min_read_length=100))
        configure_request(context, request, apply_options=apply_run_options)
        params = context.config_manager.get_nanotel_params()
        self.assertEqual(params['min_read_length'], 100)
        self.assertEqual(params['max_mismatch'], 1)
        self.assertEqual(params['tvr_patterns'], ['AACCGC'])

    def test_absent_filters_preserve_default_and_explicit_detection_can_reset(self):
        context = self.context()
        request = RunRequest(organism='human', state=InputState('trimmed'), detection=DetectionOptions())
        configure_request(context, request, apply_options=apply_run_options)
        params = context.config_manager.get_nanotel_params()
        self.assertEqual(params['min_read_length'], 2000)
        self.assertEqual(params['max_mismatch'], 0)
        self.assertEqual(params['tvr_patterns'], [])

    def test_report_mode_inheritance_and_explicit_modes(self):
        for mode, expected in ((ReportMode.INHERIT, True), (ReportMode.SUMMARY, True), (ReportMode.FULL, False)):
            with self.subTest(mode=mode):
                context = self.context()
                context.config_manager.update_nanotel_params({'summary_only': True})
                configure_request(context, RunRequest(reports=mode), apply_options=apply_run_options)
                self.assertEqual(context.config_manager.get_nanotel_params()['summary_only'], expected)

    def test_bam_stage_flags_remain_explicit_pending_authoritative_inspection(self):
        for aligned, methylation, expected in ((False, False, False), (True, False, False), (False, True, False)):
            request = RunRequest(inputs=RunInputs('input', 'bam'), state=InputState('trimmed', aligned, True),
                                 stages=StageSelection(methylation=methylation))
            self.assertEqual(execution_flags(request)['nanotel_mapping'], expected)
        with self.assertRaisesRegex(ValueError, 'MM/ML'):
            execution_flags(RunRequest(inputs=RunInputs('input', 'bam'), stages=StageSelection(methylation=True)))

    def test_filter_aliases_and_trimming_policy_are_consistent_without_detection_overrides(self):
        for adjust, expected in ((True, 134), (False, 50)):
            with self.subTest(adjust=adjust):
                context = self.context()
                request = RunRequest(state=InputState('untrimmed'), filtering=FilteringOptions(
                    max_telomere_start=50, density_threshold=.5, adjust_start_for_trimming=adjust))
                configure_request(context, request, apply_options=apply_run_options)
                params = context.config_manager.get_nanotel_params()
                self.assertEqual((params['max_telomere_start'], params['max_edge_distance']), (expected, expected))
                self.assertEqual((params['density_threshold'], params['min_density']), (.5, .5))

    def test_group_type_and_saved_project_validation(self):
        with self.assertRaises(TypeError):
            RunRequest(inputs={'path': 'reads'})
        with self.assertRaises(ValueError):
            validate_request(RunRequest(mode=RunMode.REFILTER))

    def test_post_analysis_requires_a_selected_stage(self):
        with self.assertRaises(ValueError):
            validate_request(RunRequest(operation=RunOperation.POST_ANALYSIS,
                                       stages=StageSelection(filtration=False)))

    def test_legacy_explicit_operation_preserves_configured_execution_semantics(self):
        request = RunRequest(operation=RunOperation.READS, trial_name='trial', fastq_path='reads',
                             config_data={'nanotel': {'max_mismatch': 1}}, nanotel_mapping=True,
                             run_mapping=False)
        self.assertEqual(request.output.policy, OutputPolicy.NAMED)
        self.assertIsNone(request.detection)
        self.assertFalse(request.stages.mapping)

    def test_cli_configuration_is_loaded_once_and_unsupplied_options_inherit(self):
        manager = self.context().config_manager
        arguments = SimpleNamespace(input='reads', config=None, organism='human', trim_status='trimmed',
                                    mapping=False, output_dir='out', trial_name='trial')
        with patch('telotale.application.cli_requests.ConfigManager', return_value=manager) as factory, \
             patch('telotale.application.cli_requests.resolve_trim_status', return_value=('trimmed', '')) as trim:
            request = from_arguments(arguments, RunOperation.READS)
        factory.assert_called_once()
        self.assertIs(trim.call_args.kwargs['config'], manager)
        self.assertIsNone(request.detection)
        self.assertEqual(request.reports, ReportMode.INHERIT)
        self.assertEqual(request.output.policy, OutputPolicy.NAMED)
        self.assertEqual(request.filtering.overrides(), {})

    def test_cli_refilter_uses_unique_output_and_exact_thresholds(self):
        arguments = SimpleNamespace(project='saved', config=None, organism='human', min_read_length=100,
                                    max_telomere_start=0, summary_only=False)
        request = from_arguments(arguments, mode=RunMode.REFILTER)
        self.assertEqual(request.inputs, RunInputs('saved', 'project'))
        self.assertEqual(request.output.policy, OutputPolicy.UNIQUE)
        self.assertFalse(request.filtering.adjust_start_for_trimming)
        self.assertEqual(request.filtering.min_read_length, 100)
        self.assertEqual(request.filtering.max_telomere_start, 0)
        self.assertEqual(request.reports, ReportMode.FULL)

    def test_cli_reports_never_loads_runtime_config(self):
        with patch('telotale.application.cli_requests.ConfigManager', side_effect=AssertionError('No config load')):
            request = from_arguments(SimpleNamespace(project='saved'), mode=RunMode.REPORTS)
        self.assertEqual(request.inputs.kind, 'project')

    def test_cancellation_has_one_outcome_and_one_terminal_event(self):
        events = []
        result = execution.run_outcome(RunRequest(), stop_cb=lambda: True, event_cb=events.append)
        self.assertEqual(result.status, RunStatus.CANCELLED)
        self.assertEqual(result.exit_code, 130)
        self.assertFalse(result.success)
        self.assertEqual([event.kind for event in events], [EventKind.STARTED, EventKind.CANCELLED])
        self.assertEqual(result.error_details, '')

    def test_unexpected_error_retains_type_message_traceback_and_terminal_event(self):
        events = []
        with patch.object(execution, '_execute_new_request', side_effect=OSError('disk full')):
            result = execution.run_outcome(RunRequest(), event_cb=events.append)
        self.assertEqual(result.status, RunStatus.FAILED)
        self.assertEqual(result.error_type, 'OSError')
        self.assertEqual(result.message, 'disk full')
        self.assertIn('OSError: disk full', result.error_details)
        self.assertEqual(events[-1].kind, EventKind.FAILED)

    def test_result_outputs_are_owned_and_read_only(self):
        paths = {'dashboard': Path('a.html')}
        result = RunResult(0, 'done', paths)
        paths.clear()
        self.assertEqual(result.output_paths['dashboard'], Path('a.html'))
        with self.assertRaises(TypeError):
            result.output_paths['dashboard'] = Path('wrong.html')

    def test_report_export_failure_retains_scientific_success(self):
        operator = Mock()
        operator.get_result.side_effect = [None, SimpleNamespace(success=False)]
        context = SimpleNamespace(path_manager=SimpleNamespace(get_results_dir_path=lambda: Path('results')))
        result = execution._complete_pipeline(operator, True, 0, context, Mock(), Mock())
        self.assertTrue(result.success)
        self.assertTrue(result.analysis_succeeded)
        self.assertFalse(result.reports_succeeded)
        self.assertEqual(result.output_paths['results_dir'], Path('results'))

    def test_late_stop_cannot_replace_a_committed_terminal_result(self):
        stopped = [False]
        events = []
        def execute(*args):
            stopped[0] = True
            return RunResult(0, 'already completed')
        with patch.object(execution, '_execute_new_request', side_effect=execute):
            result = execution.run_outcome(RunRequest(), stop_cb=lambda: stopped[0], event_cb=events.append)
        self.assertTrue(result.success)
        self.assertEqual(events[-1].kind, EventKind.COMPLETED)


class GroupedExecutionChecks(unittest.TestCase):
    def compare_modes(self, summary):
        import csv
        from tests.check_read_length_propagation import ReadLengthExecutionChecks
        from telotale.storage.discovery import source_files
        fixture = ReadLengthExecutionChecks()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        original, expected_ids = fixture.execute(RunMode.NEW, requested='100', summary=summary)
        current_source = None
        for mode in (RunMode.NEW, RunMode.REFILTER):
            request = RunRequest(mode=mode, operation=RunOperation.READS,
                inputs=RunInputs(str(fixture.root/'input') if mode == RunMode.NEW else str(current_source),
                                 'reads' if mode == RunMode.NEW else 'project'),
                output=RunOutput(str(fixture.root/('grouped-'+mode.value))), organism='human',
                configuration=fixture.config, state=InputState('trimmed'),
                detection=DetectionOptions(allow_mismatch=True) if mode == RunMode.NEW else None,
                filtering=FilteringOptions(min_read_length=100),
                reports=ReportMode.SUMMARY if summary else ReportMode.FULL)
            result = execution.run_outcome(request)
            self.assertTrue(result.success, result)
            self.assertTrue(result.analysis_succeeded)
            self.assertTrue(result.reports_succeeded)
            results = result.output_paths['results_dir']
            source = next(source_files(results/'nanotel', 'filtered_summary*.csv'))
            ids = [row['read_id'] for row in csv.DictReader(source.read_text(encoding='utf-8-sig').splitlines())]
            self.assertEqual(ids, expected_ids)
            self.assertEqual(ids, ['detectable_long', 'detectable_short'])
            self.assertTrue(result.output_paths['dashboard'].is_file())
            self.assertTrue((results/('nanotel_summary.xlsx' if summary else 'nanotel_results.xlsx')).is_file())
            current_source = results
        print(f'Execution contracts {"Summary" if summary else "Full"}: legacy/grouped New/Refilter identical IDs: {expected_ids}')

    def test_full_grouped_new_and_refilter_match_legacy_selected_read_ids(self):
        self.compare_modes(False)

    def test_summary_grouped_new_and_refilter_match_legacy_selected_read_ids(self):
        self.compare_modes(True)


if __name__ == '__main__':
    unittest.main()
