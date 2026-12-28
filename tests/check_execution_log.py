"""Qt regressions for visible logs across repeated workflow runs."""
import os
from pathlib import Path
import sys
import unittest

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
ROOT=Path(__file__).resolve().parents[1]
from PySide6.QtCore import QObject, QThread, Signal, Slot
from telotale.application.events import PipelineEvent, EventKind
from PySide6.QtWidgets import QApplication, QWidget, QTextEdit, QLabel, QProgressBar
from PySide6.QtTest import QTest
from telotale.ui.sections.execution_log_section import ExecutionLogSection
from telotale.ui.ui_styles import apply_global_style


class LogHost(QWidget, ExecutionLogSection):
    def __init__(self):
        super().__init__()
        self.log=QTextEdit()
        self.log.setReadOnly(True)
        self.log_dialog=None
        self.progress_stage_label=QLabel()
        self.progress_label=QLabel()
        self.progress_percent_label=QLabel()
        self.progress_bar=QProgressBar()
        self.selected_workflows={'nanotel'}
        self._nanotel_allow_mismatch=True
        self._nanotel_log_organism='mouse'
        apply_global_style(self)


class ExecutionLogChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QApplication.instance() or QApplication([])

    def setUp(self):
        self.host=LogHost()

    def tearDown(self):
        if self.host.log_dialog is not None:
            self.host.log_dialog.close()
        self.host.close()
        self.host.deleteLater()
        self.app.processEvents()

    def test_post_analysis_has_one_preparation_message_and_active_stages(self):
        h=self.host
        h._append_log('Run started')
        h._append_log('Step 3/3: Post-analysis')
        h._append_log('Preparing post-analysis...')
        h._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Post-analysis', message='Checking inputs...'))
        h._append_log('OK Methylation data detected in BAM files')
        h._append_log('Post-analysis engine: Python port')
        text=h.log.toPlainText()
        self.assertEqual(text.count('Preparing post-analysis...'),1)
        self.assertNotIn('Python port',text)
        self.assertNotIn('Methylation data detected',text)
        self.assertEqual(h.progress_stage_label.text(),'Post-analysis')
        self.assertEqual(h.progress_label.text(),'Checking inputs...')
        self.assertEqual(h.progress_bar.maximum(),0)
        for source,title in [('STEP 1: NANOTEL ANALYSIS','Telomere filtering'),
                             ('STEP 2: MAPPING ANALYSIS','Mapping filtering'),
                             ('STEP 3: METHYLATION ANALYSIS','Methylation analysis')]:
            h._append_log(source)
            h._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage=title, message='Processing methylation results...' if title == 'Methylation analysis' else 'Running...'))
            self.assertEqual(h.progress_stage_label.text(),title)
            self.assertIn(title,h.log.toPlainText())
        self.assertEqual(h.progress_label.text(),'Processing methylation results...')

    def test_post_analysis_warnings_and_errors_remain_visible(self):
        h=self.host
        h._append_log('Run started')
        h._append_log('Step 3/3: Post-analysis')
        h._append_log('WARNING: No methylation data found in BAM files')
        h._append_log('ERROR: Post-analysis engine: Python port failed')
        self.assertIn('WARNING: No methylation data found',h.log.toPlainText())
        self.assertIn('ERROR: Post-analysis engine: Python port failed',h.log.toPlainText())

    def test_new_analysis_retains_filtering_progress_labels(self):
        h=self.host
        h._append_log('Run started')
        h._append_log('Preparing post-analysis...')
        h._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Post-analysis', message='Checking inputs...'))
        h._append_log('STEP 1: NANOTEL ANALYSIS')
        h._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Telomere filtering', message='Filtering telomeric reads...'))
        self.assertEqual(h.progress_label.text(),'Filtering telomeric reads...')
        h._append_log('STEP 2: MAPPING ANALYSIS')
        h._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Mapping filtering', message='Filtering alignments...'))
        self.assertEqual(h.progress_stage_label.text(),'Mapping filtering')
        self.assertEqual(h.progress_label.text(),'Filtering alignments...')

    def test_detail_import_updates_counter_without_flooding_execution_log(self):
        self.host._append_log('Dashboard: detail loading barcode05_reads_motifs.csv.gz: 250000 records')
        self.host._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Loading barcode data', message='Motif matches: 250,000 records loaded'))
        self.assertEqual(self.host.progress_stage_label.text(), 'Loading barcode data')
        self.assertEqual(self.host.progress_label.text(), 'Motif matches: 250,000 records loaded')
        self.assertEqual(self.host.progress_bar.maximum(), 0)
        self.assertNotIn('detail loading', self.host.log.toPlainText())
        self.host._append_log('Dashboard: detail loading barcode05_reads_density.csv: 500000 records (complete)')
        self.host._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Loading barcode data', message='Density samples: 500,000 records loaded'))
        self.assertIn('Density samples: 500,000', self.host.progress_label.text())
        self.host._append_log('Dashboard: saved data loaded in 20.0s; building charts and HTML')
        self.host._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='Dashboard charts', message='Building charts and HTML...'))
        self.assertEqual(self.host.progress_stage_label.text(), 'Dashboard charts')

    def test_second_run_does_not_inherit_hidden_workflow_summary(self):
        h=self.host
        h._append_log('Run started')
        h._append_log('WORKFLOW COMPLETED SUCCESSFULLY')
        h._append_log('=== WORKFLOW SUMMARY ===')
        h.log.clear()
        h._append_log('Run started')
        h._append_log('Step 1/3: NanoTel analysis')
        h._append_log('Processing barcode01 (73 FASTQ files)...')
        h._append_log('processing chunk 1 ...')
        h._on_pipeline_event(PipelineEvent(EventKind.STAGE, stage='NanoTel analysis', message='Processing barcode01'))
        self.assertIn('Run started',h.log.toPlainText())
        self.assertIn('Step 1/3',h.log.toPlainText())
        self.assertIn('barcode01',h.log.toPlainText())
        self.assertIn('barcode01',h.progress_label.text())

    def test_run_completion_and_result_path_are_visible_after_internal_summary(self):
        h=self.host
        h._append_log('WORKFLOW COMPLETED SUCCESSFULLY')
        h._append_log('=== WORKFLOW SUMMARY ===')
        h._append_log('nanotel: SUCCESS')
        h._append_log('Workflow completed successfully')
        h._append_log('Total run time: 10.0s')
        h._append_log('Results: C:/analysis/results')
        text=h.log.toPlainText()
        self.assertIn('Workflow completed successfully',text)
        self.assertIn('Total run time:',text)
        self.assertIn('Results:',text)
        self.assertNotIn('nanotel: SUCCESS',text)

    def test_warnings_and_errors_are_not_swallowed_by_a_hidden_block(self):
        for opening in ('=== WORKFLOW SUMMARY ===','Log Path: previous-run.log'):
            for message in ('WARNING: export incomplete','ERROR: cannot write report','Cancelled by user'):
                with self.subTest(opening=opening,message=message):
                    self.host._append_log(opening)
                    self.host._append_log(message)
                    self.assertIn(message,self.host.log.toPlainText())

    def test_fresh_run_discards_partial_environment_and_stats_buffers(self):
        h=self.host
        h._hide_r_environment_details=True
        h._hide_next_nanotel_input_path=True
        h._hide_next_nanotel_result_path=True
        h._nanotel_stat_values_pending=True
        h._nanotel_stat_title='old table'
        h._nanotel_stat_tables={'old':['1']*6}
        h._shown_nanotel_result_dirs={'old folder'}
        h._append_log('Run started')
        self.assertIn('Run started',h.log.toPlainText())
        self.assertFalse(h._hide_r_environment_details)
        self.assertFalse(h._nanotel_stat_values_pending)
        self.assertEqual(h._nanotel_stat_tables,{})
        self.assertEqual(h._shown_nanotel_result_dirs,set())
        self.assertEqual(h._nanotel_log_organism,'mouse')
        self.assertTrue(h._nanotel_allow_mismatch)

    def test_new_run_clears_stale_refiltering_log_state(self):
        h=self.host
        h._hide_workflow_summary=True
        h._append_log('Run started')
        self.assertFalse(h._recalculate_log)
        self.assertIn('Run started',h.log.toPlainText())

    def test_worker_thread_messages_reach_the_gui_after_a_previous_run(self):
        h=self.host
        h._append_log('=== WORKFLOW SUMMARY ===')
        h.log.clear()
        receivers=[]
        class TrackingLog(QTextEdit):
            def append(self, value):
                receivers.append(QThread.currentThread()==h.thread())
                super().append(value)
        class Producer(QObject):
            log=Signal(str)
            finished=Signal()
            @Slot()
            def run(self):
                for message in ('Run started','Step 1/3: NanoTel analysis','Processing barcode01 (73 FASTQ files)...'):
                    self.log.emit(message)
                self.finished.emit()
        h.log=TrackingLog()
        thread=QThread()
        producer=Producer()
        producer.moveToThread(thread)
        producer.log.connect(h._append_log)
        producer.finished.connect(producer.deleteLater)
        producer.finished.connect(thread.quit)
        thread.started.connect(producer.run)
        thread.start()
        try:
            for _ in range(100):
                QTest.qWait(10)
                if not thread.isRunning() and 'barcode01' in h.log.toPlainText():
                    break
            self.assertIn('Run started',h.log.toPlainText())
            self.assertIn('barcode01',h.log.toPlainText())
            self.assertTrue(receivers and all(receivers))
        finally:
            thread.quit()
            thread.wait(3000)

    def test_reopening_dialog_preserves_visible_messages(self):
        h=self.host
        h._append_log('Run started')
        h._open_execution_log_dialog()
        dialog=h.log_dialog
        self.app.processEvents()
        self.assertTrue(h.log.isVisible())
        h.log_dialog.close()
        h._append_log('Step 1/3: NanoTel analysis')
        h._open_execution_log_dialog()
        self.app.processEvents()
        self.assertIs(h.log_dialog,dialog)
        self.assertIn('Step 1/3',h.log.toPlainText())
        self.assertTrue(h.log.isVisible())


if __name__=='__main__':
    unittest.main(verbosity=2)
