"""GUI responsiveness, background-worker ownership and stale-input handling."""
import os
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import patch
from PySide6.QtCore import QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from telotale.ui.app_window import AppWindow
from telotale.application.models import RunResult, RunRequest
from telotale.application.preparation import PreparationRequest, PreparedInputs
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.analysis.inputs.trimming import TrimDetection
from tests.check_trim_status_and_archived_sources import reads, write_fastq


class PreparationUiChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory(prefix='telotale-preparation-ui-')
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.window = AppWindow(settings_path=self.root / 'profiles.json')
        self.errors = []
        self.error_patch = patch.object(self.window, '_show_error_dialog', side_effect=lambda *args: self.errors.append(args))
        self.error_patch.start()
        self.addCleanup(self.error_patch.stop)
        self.worker_threads = []
        self.ui_threads = []

    def tearDown(self):
        self.window._shutdown_preparation()
        self.wait_until(lambda: not self.window._is_workflow_running())
        self.window.close()
        self.window.deleteLater()
        self.app.processEvents()

    def wait_until(self, predicate, timeout=6):
        deadline = time.monotonic() + timeout
        while not predicate() and time.monotonic() < deadline:
            QTest.qWait(10)
        self.assertTrue(predicate(), 'Timed out waiting for Qt worker cleanup')
        self.app.processEvents()

    def queue_input(self, name):
        self.window._queue_preparation(PreparationRequest('run', (('fastq', name),),
            frozenset({'nanotel'}), RunRequest(do_nanotel=True, fastq_path=name)))

    def delayed_input(self, request, *, stop_cb, progress, ignore_cancel=False):
        self.worker_threads.append(threading.get_ident())
        for _ in range(40):
            if not ignore_cancel and stop_cb():
                raise WorkflowCancelled()
            time.sleep(.01)
        return PreparedInputs(trim_status='trimmed')

    def heartbeat(self):
        ticks = []
        timer = QTimer(self.window)
        timer.setInterval(10)
        timer.timeout.connect(lambda: ticks.append(time.monotonic()))
        timer.start()
        return timer, ticks

    def assert_heartbeat(self, timer, ticks):
        timer.stop()
        self.assertGreaterEqual(len(ticks), 15)
        self.assertLess(max(b - a for a, b in zip(ticks, ticks[1:])), .15)
        self.assertTrue(all(thread != threading.main_thread().ident for thread in self.worker_threads))
        print(f'Input preparation GUI heartbeat: {len(ticks)} ticks; maximum gap {max(b-a for a,b in zip(ticks,ticks[1:]))*1000:.1f} ms')

    def test_input_preparation_keeps_event_loop_responsive(self):
        applied = []
        timer, ticks = self.heartbeat()
        def apply(outcome):
            self.ui_threads.append(threading.get_ident())
            applied.append(outcome)
        with patch('telotale.ui.workers.preparation_worker.prepare_inputs', side_effect=self.delayed_input), \
             patch.object(self.window, '_continue_prepared_run', side_effect=apply):
            self.queue_input('reads')
            self.wait_until(lambda: not self.window._is_preparing())
        self.assertEqual(len(applied), 1)
        self.assertEqual(self.ui_threads, [threading.main_thread().ident])
        self.assert_heartbeat(timer, ticks)

    def test_delayed_bam_inspection_runs_off_thread_and_preserves_owned_run_options(self):
        path = self.root / 'bam/barcode01/a.bam'
        path.parent.mkdir(parents=True)
        path.touch()
        self.window.selected_workflows = {'nanotel'}
        self.window._select_input('bam')
        self.window.input_path.setText(str(path.parent.parent))
        self.window.output_input['edit'].setText(str(self.root / 'outputs'))
        self.window.read_length.setText('100')
        calls = []
        def inspect(path, **options):
            self.worker_threads.append(threading.get_ident())
            for _ in range(40):
                options['check_cancelled']()
                time.sleep(.01)
            return dict(is_aligned=True, has_modifications=True, bam_files=1, errors=[])
        def start(inputs, flags, request):
            self.ui_threads.append(threading.get_ident())
            calls.append(request)
        timer, ticks = self.heartbeat()
        with patch('telotale.application.preparation.shutil.which', return_value='samtools'), \
             patch('telotale.application.preparation.inspect_bam_directory', side_effect=inspect) as probe, \
             patch('telotale.application.preparation.detect_trim_status', return_value=TrimDetection('trimmed', 0, 200, 200, 'telomeric reads')), \
             patch.object(self.window, '_start_workflow', side_effect=start):
            self.window.show_log_dialog()
            self.window.show_log_dialog()  # Duplicate click may only show the existing log.
            self.window.read_length.setText('9000')
            self.wait_until(lambda: not self.window._is_preparing())
        self.assertEqual(probe.call_count, 1)
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0].read_length, '100')
        self.assertTrue(calls[0].bam_is_aligned)
        self.assertEqual(self.ui_threads, [threading.main_thread().ident])
        self.assert_heartbeat(timer, ticks)

    def test_duplicate_preparation_reuses_worker(self):
        with patch('telotale.ui.workers.preparation_worker.prepare_inputs', side_effect=self.delayed_input) as prepare, \
             patch.object(self.window, '_continue_prepared_run'):
            self.queue_input('same')
            self.queue_input('same')
            self.wait_until(lambda: not self.window._is_preparing())
        self.assertEqual(prepare.call_count, 1)

    def test_changed_input_discards_stale_result(self):
        applied = []
        def prepare(request, **kwargs):
            return self.delayed_input(request, **kwargs, ignore_cancel=True)
        with patch('telotale.ui.workers.preparation_worker.prepare_inputs', side_effect=prepare), \
             patch.object(self.window, '_continue_prepared_run', side_effect=lambda out: applied.append(dict(out.request.inputs)['fastq'])):
            self.queue_input('old')
            QTest.qWait(60)
            self.window._on_preparation_input_changed()
            self.queue_input('new')
            self.wait_until(lambda: not self.window._is_preparing())
        self.assertEqual(applied, ['new'])

    def test_cancellation_stops_preparation_without_starting_workflow(self):
        with patch('telotale.ui.workers.preparation_worker.prepare_inputs', side_effect=self.delayed_input), \
             patch.object(self.window, '_continue_prepared_run') as start:
            self.queue_input('cancel')
            QTest.qWait(50)
            self.window._handle_cancel()
            self.wait_until(lambda: not self.window._is_preparing())
        start.assert_not_called()
        self.assertTrue(self.window.run_btn.isEnabled())
        self.assertIn('cancelled', self.window.input_status.text())

    def test_closing_window_cancels_and_waits_asynchronously(self):
        self.window.show()
        with patch('telotale.ui.workers.preparation_worker.prepare_inputs', side_effect=self.delayed_input):
            self.queue_input('close')
            QTest.qWait(50)
            started = time.monotonic()
            self.window.close()
            self.assertLess(time.monotonic() - started, .15)
            self.wait_until(lambda: not self.window._is_preparing())
            self.wait_until(lambda: not self.window.isVisible())
        self.assertIsNone(self.window.preparation_worker)

    def test_application_shutdown_joins_worker(self):
        with patch('telotale.ui.workers.preparation_worker.prepare_inputs', side_effect=self.delayed_input):
            self.queue_input('shutdown')
            QTest.qWait(50)
            thread = self.window.preparation_thread
            self.window._shutdown_preparation()
            self.assertFalse(thread.isRunning())
        self.assertFalse(self.window._is_preparing())

    def test_missing_bam_tool_restores_controls_and_does_not_start_workflow(self):
        path = self.root / 'bam/barcode01/a.bam'
        path.parent.mkdir(parents=True)
        path.touch()
        self.window.selected_workflows = {'nanotel'}
        self.window._select_input('bam')
        self.window.input_path.setText(str(path.parent.parent))
        self.window.output_input['edit'].setText(str(self.root / 'outputs'))
        with patch('telotale.application.preparation.shutil.which', return_value=None), \
             patch.object(self.window, '_start_workflow') as start:
            self.window.show_log_dialog()
            self.wait_until(lambda: not self.window._is_preparing())
        start.assert_not_called()
        self.assertIn('samtools', self.window.input_status.text())
        self.assertTrue(self.errors)
        self.assertTrue(self.window.run_btn.isEnabled())
        self.assertEqual(self.window.progress_bar.maximum(), 100)

    def test_unclear_trimming_question_is_presented_on_gui_thread_and_can_cancel(self):
        path = self.root / 'reads/barcode01/a.fastq'
        write_fastq(path, reads(10, barcode=False))
        self.window.selected_workflows = {'nanotel'}
        self.window._select_input('fastq')
        self.window.input_path.setText(str(path.parent.parent))
        self.window.output_input['edit'].setText(str(self.root / 'outputs'))
        def prompt(inputs, flags, prepared):
            self.ui_threads.append(threading.get_ident())
            self.assertIsNone(prepared.trim_status)
            return False
        with patch.object(self.window, '_prompt_non_pod5_trim_status', side_effect=prompt), \
             patch.object(self.window, '_start_workflow') as start:
            self.window.show_log_dialog()
            self.wait_until(lambda: not self.window._is_preparing())
        self.assertEqual(self.ui_threads, [threading.main_thread().ident])
        start.assert_not_called()
        self.assertTrue(self.window.run_btn.isEnabled())
        self.assertEqual(self.window.progress_bar.maximum(), 100)

    def test_trimming_failure_preserves_context_and_restores_controls(self):
        path = self.root / 'reads/barcode01/a.fastq'
        write_fastq(path, reads(10, barcode=False))
        self.window.selected_workflows = {'nanotel'}
        self.window._select_input('fastq')
        self.window.input_path.setText(str(path.parent.parent))
        self.window.output_input['edit'].setText(str(self.root / 'outputs'))
        with patch('telotale.application.preparation.detect_trim_status', side_effect=OSError('Cannot sample input.fastq')), \
             patch.object(self.window, '_start_workflow') as start:
            self.window.show_log_dialog()
            self.wait_until(lambda: not self.window._is_preparing())
        self.assertIn('Cannot sample input.fastq', self.window.input_status.text())
        self.assertTrue(self.errors)
        self.assertTrue(self.window.run_btn.isEnabled())
        start.assert_not_called()

    def test_fastq_preparation_hands_off_to_unified_execution(self):
        path = self.root / 'reads/barcode01/a.fastq'
        write_fastq(path, reads(300, barcode=False))
        self.window.selected_workflows = {'nanotel'}
        self.window._select_input('fastq')
        self.window.input_path.setText(str(path.parent.parent))
        self.window.output_input['edit'].setText(str(self.root / 'outputs'))
        calls = []
        def execute(request, **callbacks):
            self.worker_threads.append(threading.get_ident())
            calls.append(request)
            return RunResult(0, 'Prepared input reached unified engine')
        with patch('telotale.ui.workers.worker_thread.execute_run', side_effect=execute), \
             patch('telotale.ui.app_window.QMessageBox.exec', return_value=0):
            self.window.show_log_dialog()
            self.wait_until(lambda: not self.window._is_preparing())
            self.wait_until(lambda: not self.window._is_workflow_running())
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0].non_pod5_trim_status, 'trimmed')
        self.assertNotEqual(self.worker_threads[-1], threading.main_thread().ident)
        self.assertFalse(self.errors)


if __name__ == '__main__':
    unittest.main()
