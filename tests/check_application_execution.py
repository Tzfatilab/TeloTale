"""Shared execution contracts and adapter-independent run modes."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch
import tempfile
import unittest

from telotale.application import execution
from telotale.application.models import RunRequest, RunResult, RunMode, RunOperation
from telotale.application.events import PipelineEvent, EventKind
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class ApplicationExecutionChecks(unittest.TestCase):
    def test_request_owns_config_snapshot_and_uses_explicit_modes(self):
        config = {'nanotel': {'max_mismatch': 1}}
        request = RunRequest(mode='refilter', config_data=config)
        config['nanotel']['max_mismatch'] = 0
        self.assertEqual(request.config_data['nanotel']['max_mismatch'], 1)
        self.assertEqual(request.mode, RunMode.REFILTER)
        with self.assertRaises(ValueError):
            RunRequest(mode='not-a-mode')

    def test_new_request_returns_typed_outcome_and_events(self):
        events = []
        request = RunRequest(do_nanotel=True)
        with patch.object(execution, '_execute_new_request', return_value=RunResult(0, 'completed')) as execute:
            outcome = execution.run(request, event_cb=events.append)
        self.assertIsInstance(outcome, RunResult)
        self.assertTrue(outcome.success)
        self.assertEqual(events[0].kind, EventKind.STARTED)
        self.assertEqual(events[-1].kind, EventKind.COMPLETED)
        self.assertTrue(execute.call_args.args[0].do_nanotel)

    def test_reports_only_never_dispatches_scientific_processing(self):
        events = []
        with patch('telotale.reports.publication.rebuild_reports', return_value=Path('dashboard.html')) as rebuild, \
             patch.object(execution, '_execute_new_request') as fresh, \
             patch.object(execution, '_execute_configured_request') as configured:
            outcome = execution.run(RunRequest(mode=RunMode.REPORTS, project_path='saved'), event_cb=events.append)
        rebuild.assert_called_once()
        self.assertEqual(rebuild.call_args.args, ('saved',))
        fresh.assert_not_called()
        configured.assert_not_called()
        self.assertEqual(outcome.output_paths['dashboard'], Path('dashboard.html'))
        self.assertTrue(outcome.reports_succeeded)
        self.assertIn(EventKind.REPORT_READY, [event.kind for event in events])

    def test_refilter_uses_saved_source_service(self):
        request = RunRequest(mode=RunMode.REFILTER, project_path='saved')
        with patch.object(execution, '_execute_saved_request', return_value=RunResult(0, 'refiltered')) as saved, \
             patch.object(execution, '_execute_new_request') as fresh:
            outcome = execution.run(request)
        self.assertTrue(outcome.success)
        self.assertIs(saved.call_args.args[0], request)
        fresh.assert_not_called()

    def test_explicit_cli_operation_uses_the_shared_service(self):
        request = RunRequest(operation=RunOperation.READS, apply_options=False)
        with patch.object(execution, '_execute_configured_request', return_value=RunResult(0, 'completed')) as configured:
            self.assertTrue(execution.run(request).success)
        self.assertIs(configured.call_args.args[0], request)

    def test_cancellation_and_errors_remain_distinct_from_success(self):
        for error, kind in ((WorkflowCancelled(), EventKind.CANCELLED), (ValueError('bad input'), EventKind.FAILED)):
            with self.subTest(kind=kind):
                events = []
                with patch.object(execution, '_execute_new_request', side_effect=error):
                    with self.assertRaises(type(error)):
                        execution.run(RunRequest(), event_cb=events.append)
                self.assertEqual(events[-1].kind, kind)
                self.assertNotIn(EventKind.COMPLETED, [event.kind for event in events])

    def test_context_logging_forwards_events_without_parsing_log_text(self):
        from telotale.infrastructure.logging.logger import WorkflowLogger
        events=[]
        def sink(message):
            pass
        sink.event=events.append
        callback=execution._make_log_callback(sink)
        logger=WorkflowLogger(log_callback=callback)
        try:
            logger.event(PipelineEvent(EventKind.PROGRESS, stage='Reports', completed=1, total=2))
        finally:
            logger.close()
        self.assertEqual(events[0].percent, 50)

    def test_run_releases_owned_log_files_on_every_exit(self):
        from telotale.application.context import setup_context
        for error in (None, ValueError('failed stage'), WorkflowCancelled()):
            with self.subTest(error=error), tempfile.TemporaryDirectory() as directory:
                loggers = []
                def execute(*args):
                    context = setup_context('cleanup', directory, log_callback=lambda message: None)
                    loggers.append(context.logger)
                    if error is not None:
                        raise error
                    return RunResult(0, 'done')
                with patch.object(execution, '_execute_new_request', side_effect=execute):
                    if error is None:
                        execution.run(RunRequest())
                    else:
                        with self.assertRaises(type(error)):
                            execution.run(RunRequest())
                self.assertEqual(loggers[0].logger.handlers, [])
                loggers[0].log_file_path.unlink()

    def test_loggers_do_not_replace_another_runs_handlers(self):
        from telotale.infrastructure.logging.logger import WorkflowLogger
        first_messages, second_messages = [], []
        first = WorkflowLogger(log_callback=first_messages.append)
        second = WorkflowLogger(log_callback=second_messages.append)
        try:
            first.info('first')
            second.info('second')
            first.close()
            second.info('still open')
            self.assertEqual(first_messages, ['first'])
            self.assertEqual(second_messages, ['second', 'still open'])
        finally:
            first.close()
            second.close()

    def test_progress_clamps_counts_and_handles_unknown_totals(self):
        self.assertEqual(PipelineEvent(EventKind.PROGRESS, completed=4, total=3).percent, 100)
        self.assertEqual(PipelineEvent(EventKind.PROGRESS, completed=-1, total=3).percent, 0)
        self.assertIsNone(PipelineEvent(EventKind.PROGRESS, completed=0, total=0).percent)

    def test_identical_read_operation_uses_same_stage_for_both_clients(self):
        operator = Mock()
        operator.run_nanotel_workflow.return_value = True
        options = dict(operator=operator, context=Mock(), pod5_path='', fastq_path='reads', bam_path='',
                       organism='human', do_basecalling=False, do_nanotel=True, log=Mock(),
                       check_cancelled=Mock(), has_methylation=False, align_during_basecalling=False,
                       nanotel_mapping=True, bam_is_aligned=False)
        self.assertTrue(execution._dispatch_workflow(**options))
        desktop_call = operator.run_nanotel_workflow.call_args
        operator.reset_mock()
        self.assertTrue(execution._dispatch_workflow(**options, operation=RunOperation.READS))
        self.assertEqual(operator.run_nanotel_workflow.call_args, desktop_call)


if __name__ == '__main__':
    unittest.main()
