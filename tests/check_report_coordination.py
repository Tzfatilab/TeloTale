"""Publication and failed-analysis recovery belong to application coordination."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch
import unittest
from telotale.application.orchestrator import WorkflowOperator
from telotale.application.stages import ProcessorResult
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class ReportCoordinationChecks(unittest.TestCase):
    def operator(self, phase='validation'):
        operator = WorkflowOperator.__new__(WorkflowOperator)
        config = Mock()
        config.get_nanotel_params.return_value = {'summary_only': True}
        config.get_post_analysis_params.return_value = {'run_nanotel_analysis': True}
        operator.context = SimpleNamespace(config_manager=config, logger=Mock(), command_executor=Mock())
        operator.results = {'post_analyzer': ProcessorResult(False, error='failure', statistics={'failure_phase': phase})}
        operator._run_step = Mock(return_value=None)
        operator.post_analyzer = Mock()
        operator.post_analyzer.execute.return_value = ProcessorResult(True)
        return operator

    def test_mapping_failure_retries_scientific_filtering_then_publishes_summary(self):
        operator = self.operator()
        with patch('telotale.reports.summary.publish_summary_report', return_value=Path('summary.xlsx')) as publish, \
             patch('telotale.reports.summary.recovery_workbook') as recovery:
            self.assertIsNone(operator.run_post_analysis(run_mapping=True))
        operator.post_analyzer.execute.assert_called_once_with(True, False, False)
        publish.assert_called_once_with(operator.context)
        recovery.assert_not_called()
        self.assertFalse(operator.results['post_analyzer'].success)

    def test_failed_filter_retry_uses_non_destructive_recovery(self):
        operator = self.operator()
        operator.post_analyzer.execute.return_value = ProcessorResult(False, error='filter failed')
        with patch('telotale.reports.summary.publish_summary_report') as publish, \
             patch('telotale.reports.summary.recovery_workbook', return_value=Path('summary.xlsx')) as recovery:
            self.assertIsNone(operator.run_post_analysis(run_mapping=True))
        publish.assert_not_called()
        recovery.assert_called_once_with(operator.context)

    def test_later_execution_failure_preserves_completed_filtering_without_retry(self):
        operator = self.operator('execution')
        with patch('telotale.reports.summary.recovery_workbook') as recovery:
            self.assertIsNone(operator.run_post_analysis(run_mapping=True))
        operator.post_analyzer.execute.assert_not_called()
        recovery.assert_called_once_with(operator.context)

    def test_report_cancellation_propagates_during_recovery(self):
        operator = self.operator()
        with patch('telotale.reports.summary.publish_summary_report', side_effect=WorkflowCancelled()):
            with self.assertRaises(WorkflowCancelled):
                operator.run_post_analysis(run_mapping=True)

    def test_validation_without_filtration_never_publishes_a_recovery_workbook(self):
        operator = self.operator()
        with patch('telotale.reports.summary.recovery_workbook') as recovery:
            self.assertIsNone(operator.run_post_analysis(run_filtration=False, run_mapping=True))
        recovery.assert_not_called()
        operator.post_analyzer.execute.assert_not_called()


if __name__ == '__main__':
    unittest.main()
