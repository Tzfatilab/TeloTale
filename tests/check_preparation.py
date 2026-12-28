"""Headless input preparation, cancellation and real metadata probes."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile
import time
from threading import Event, Timer
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from openpyxl import Workbook

from telotale.application.models import RunRequest
from telotale.application.preparation import PreparationRequest, prepare_inputs, preparation_failure
from telotale.application.validation import validate_mode_inputs
from telotale.storage.bam_inspection import inspect_bam_directory
from telotale.infrastructure.external_tools.probes import MissingToolError, probe_executor
from telotale.infrastructure.external_tools.commands import CommandExecutor
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.analysis.inputs.trimming import detect_trim_status
from telotale.workflow.stages.project_sources import ProjectSources
from tests.check_command_executor import RecordingLogger, process_alive
from tests.check_trim_status_and_archived_sources import reads, write_fastq


class PreparationChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='telotale-preparation-tests-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.inputs = dict(pod5='', fastq='', bam='', nanotel='', project='')
        self.logger = RecordingLogger(self.root)
        self.executor = CommandExecutor(self.logger, cleanup_timeout=0.2)

    def request(self, kind='fastq', purpose='run', **options):
        inputs = dict(self.inputs, **{kind: str(self.root / kind)})
        return PreparationRequest(purpose, tuple(inputs.items()), frozenset({'nanotel'}),
            RunRequest(do_nanotel=True, **options))

    def project(self):
        results = self.root / 'project/results'
        (results / 'nanotel').mkdir(parents=True)
        (results / 'reports').mkdir()
        (results / 'nanotel/barcode01_summary.csv').write_text('sequence_ID,length\nr1,860\n')
        params = dict(telomere_pattern='CCCTAA', max_mismatch=1, tvr_patterns=[],
                      min_read_length=100, max_telomere_start=50, density_threshold=.75)
        (results / 'reports/post_analysis_config.json').write_text(json.dumps(
            dict(organism='human', nanotel_analysis=params)))
        return results.parent

    def test_lightweight_validation_does_not_touch_files_or_tools(self):
        with patch.object(Path, 'exists', side_effect=AssertionError('No GUI stat')), \
             patch.object(Path, 'resolve', side_effect=AssertionError('No GUI resolve')):
            self.assertEqual(validate_mode_inputs(dict(self.inputs, fastq='input'), {'nanotel'}, check_files=False), [])
            self.assertEqual(validate_mode_inputs(dict(self.inputs, project='saved'), {'post_analysis'}, check_files=False), [])

    def test_request_owns_configuration_snapshot(self):
        data = {'nanotel': {'min_read_length': 100}}
        run = RunRequest(config_data=data)
        request = PreparationRequest('run', tuple(self.inputs.items()), {'nanotel'}, run)
        run.config_data['nanotel']['min_read_length'] = 9000
        self.assertEqual(request.run_request.config_data['nanotel']['min_read_length'], 100)
        self.assertIsInstance(request.workflows, frozenset)

    def test_fastq_preparation_preserves_trimming_detection(self):
        write_fastq(self.root / 'fastq/barcode01/reads.fastq', reads(300, barcode=True))
        statuses = []
        result = prepare_inputs(self.request(), progress=statuses.append)
        self.assertEqual(result.trim_status, 'untrimmed')
        self.assertIn('Detected untrimmed', result.trim_note)
        self.assertIn('Detecting trimming status...', statuses)

    def test_unclear_trim_status_is_returned_for_gui_question(self):
        write_fastq(self.root / 'fastq/barcode01/reads.fastq', reads(10, barcode=False))
        self.assertIsNone(prepare_inputs(self.request()).trim_status)

    def test_missing_input_is_invalid_and_does_not_start_analysis(self):
        with self.assertRaises(ValueError) as caught:
            prepare_inputs(self.request())
        self.assertEqual(preparation_failure(caught.exception).category, 'invalid_input')

    def test_cancellation_precedes_all_io(self):
        with patch.object(ProjectSources, 'inspect', side_effect=AssertionError('Must not inspect')):
            with self.assertRaises(WorkflowCancelled):
                prepare_inputs(self.request(kind='project', purpose='project'), stop_cb=lambda: True)

    def test_fastq_sampling_observes_cancellation(self):
        write_fastq(self.root / 'fastq/barcode01/reads.fastq', reads(300, barcode=True))
        checks = []
        def check():
            checks.append(1)
            if len(checks) > 20:
                raise WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):
            detect_trim_status(self.root / 'fastq', check_cancelled=check)

    def test_project_load_returns_original_filters_and_organism(self):
        self.project()
        result = prepare_inputs(self.request(kind='project', purpose='project'))
        self.assertEqual(result.project.params['min_read_length'], 100)
        self.assertEqual(result.project.organism, 'human')

    def test_invalid_project_is_not_silently_accepted(self):
        (self.root / 'project').mkdir()
        with self.assertRaises(ValueError) as caught:
            prepare_inputs(self.request(kind='project', purpose='project'))
        self.assertIn('original', str(caught.exception))

    def test_large_workbook_metadata_can_cancel_and_is_closed(self):
        path = self.root / 'sources.xlsx'
        book = Workbook(write_only=True)
        book.create_sheet('_source_barcode01').append(['sequence_ID', 'length'])
        metadata = book.create_sheet('_source_Run metadata')
        metadata.append(['Field', 'Part', 'Value'])
        payload = json.dumps({'note': 'x' * 500000})
        for number, start in enumerate(range(0, len(payload), 100), 1):
            metadata.append(['settings', number, payload[start:start + 100]])
        book.save(path)
        book.close()
        from telotale.workflow.stages import project_sources as module
        original = module.load_workbook
        opened = []
        def load(*args, **kwargs):
            value = original(*args, **kwargs)
            opened.append(value)
            return value
        count = 0
        def check():
            nonlocal count
            count += 1
            if count == 20:
                raise WorkflowCancelled()
        with patch.object(module, 'load_workbook', side_effect=load):
            with self.assertRaises(WorkflowCancelled):
                ProjectSources._workbook_sources(path, check)
        self.assertTrue(opened)
        self.assertTrue(all(book._archive.fp is None for book in opened))

    def test_bam_missing_tool_has_distinct_error(self):
        path = self.root / 'bam/barcode01/a.bam'
        path.parent.mkdir(parents=True)
        path.touch()
        with patch('telotale.application.preparation.shutil.which', return_value=None):
            with self.assertRaises(MissingToolError) as caught:
                prepare_inputs(self.request(kind='bam'))
        self.assertEqual(preparation_failure(caught.exception).category, 'missing_tool')

    def test_failure_categories_preserve_context(self):
        for error, category in ((PermissionError('denied'), 'unreadable_input'),
                                (TimeoutError('late'), 'timeout'),
                                (subprocess.CalledProcessError(7, 'samtools'), 'tool_failure'),
                                (RuntimeError('unexpected detail'), 'unexpected')):
            failure = preparation_failure(error)
            self.assertEqual(failure.category, category)
            self.assertIn(str(error), failure.details)

    @unittest.skipUnless(shutil.which('samtools'), 'Samtools not available')
    def test_real_large_bam_probes_alignment_and_tags(self):
        sam = self.root / 'large.sam'
        with sam.open('w') as stream:
            stream.write('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10000\n')
            for i in range(12000):
                stream.write(f'r{i}\t0\tchr1\t1\t60\t1000M\t*\t0\t0\t' + 'C' * 1000 + '\t*\tMM:Z:C+m,0;\tML:B:C,255\n')
        bam = self.root / 'large.bam'
        subprocess.run(['samtools', 'view', '-b', '-o', str(bam), str(sam)], check=True, capture_output=True)
        result = inspect_bam_directory(bam, executor=self.executor)
        self.assertEqual((result['is_aligned'], result['has_modifications']), (True, True))
        self.assertFalse(result['errors'])

    @unittest.skipUnless(shutil.which('samtools'), 'Samtools not available')
    def test_invalid_bam_stays_unknown_with_tool_diagnostics(self):
        path = self.root / 'bad.bam'
        path.write_text('not a BAM')
        result = inspect_bam_directory(path, executor=self.executor)
        self.assertIsNone(result['is_aligned'])
        self.assertIsNone(result['has_modifications'])
        self.assertTrue(result['errors'])

    def test_unreadable_input_preserves_its_error_category(self):
        directory = self.root / 'fastq'
        directory.mkdir()
        with patch('telotale.storage.inputs.input_files', side_effect=PermissionError('Access denied to sample')):
            with self.assertRaises(PermissionError) as caught:
                prepare_inputs(self.request())
        self.assertEqual(preparation_failure(caught.exception).category, 'unreadable_input')
        self.assertIn('Access denied', str(caught.exception))

    def test_project_deadline_is_checked_after_atomic_library_read(self):
        def slow_project(*args, **kwargs):
            time.sleep(.03)
            return SimpleNamespace(params={})
        request = PreparationRequest('project', (('project', str(self.root)),), timeout=.01)
        with patch.object(ProjectSources, 'inspect', side_effect=slow_project):
            with self.assertRaises(TimeoutError):
                prepare_inputs(request)

    def test_invalid_saved_numeric_settings_fail_before_gui_presentation(self):
        with patch.object(ProjectSources, 'inspect', return_value=SimpleNamespace(params={'density_threshold': 'bad'})):
            with self.assertRaisesRegex(ValueError, 'density_threshold'):
                prepare_inputs(self.request(kind='project', purpose='project'))

    def test_bam_cancellation_reaps_a_silent_probe_through_shared_executor(self):
        path = self.root / 'cancel.bam'
        path.touch()
        stopped, processes, timers = Event(), [], []
        original = self.executor.popen
        def check():
            if stopped.is_set():
                raise WorkflowCancelled()
        def start(*args, **kwargs):
            value = original([sys.executable, '-c', 'import time;time.sleep(10)'], **kwargs)
            processes.append(value)
            timer = Timer(.15, stopped.set)
            timers.append(timer)
            timer.start()
            return value
        try:
            with patch('telotale.storage.bam_inspection.shutil.which', return_value='samtools'), \
                 patch.object(self.executor, 'popen', side_effect=start):
                with self.assertRaises(WorkflowCancelled):
                    inspect_bam_directory(path, executor=self.executor, check_cancelled=check)
        finally:
            for timer in timers:
                timer.cancel()
                timer.join()
        self.assertTrue(processes)
        deadline = time.monotonic() + 2
        while any(process_alive(process.pid) for process in processes) and time.monotonic() < deadline:
            time.sleep(.01)
        self.assertTrue(all(process.poll() is not None and not process_alive(process.pid) for process in processes))
        self.assertTrue(all(process.stdout.closed and (process.stderr is None or process.stderr.closed) for process in processes))

    def test_probe_timeout_reaps_a_silent_real_process(self):
        processes = []
        original = self.executor.popen
        def start(*args, **kwargs):
            value = original(*args, **kwargs)
            processes.append(value)
            return value
        with patch.object(self.executor, 'popen', side_effect=start):
            with self.assertRaises(TimeoutError):
                with probe_executor(self.executor, timeout=.15) as runner:
                    with runner.managed_process([sys.executable, '-c', 'import time;time.sleep(10)'],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
                        self.assertEqual(process.stdout.read(), '')
                        runner.check_cancelled()
        self.assertTrue(processes)
        deadline = time.monotonic() + 2
        while any(process_alive(process.pid) for process in processes) and time.monotonic() < deadline:
            time.sleep(.01)
        self.assertTrue(all(process.poll() is not None and not process_alive(process.pid) for process in processes))


if __name__ == '__main__':
    unittest.main()
