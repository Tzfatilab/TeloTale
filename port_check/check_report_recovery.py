"""Regression tests for large-run report recovery (no R or sequencing tools)."""
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dorado_workflow.reports.storage.scratch import report_scratch_directory
from dorado_workflow.reports.storage.html_stream import TrackSpool
from dorado_workflow.reports.storage.track_store import TrackStore
from dorado_workflow.reports.interactive.models import Fact, Availability
from dorado_workflow.reports.storage.source_archive import ArchivedSource
from dorado_workflow.post_analysis.filtering import find_nanotel_summary_files, process_nanotel_barcode
from dorado_workflow.utils.cancellation import WorkflowCancelled


class ReportRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def test_spill_and_spool_use_run_disk_even_with_unusable_system_tmp(self):
        scratch = report_scratch_directory(self.root/'results')
        self.assertEqual(scratch, (self.root/'processing/report_temp').resolve())
        with patch.object(tempfile, 'tempdir', str(self.root/'missing-system-tmp')):
            store = TrackStore(scratch)
            try:
                stored = store.put(Fact(Availability.AVAILABLE, [1, 2, 3]))
                self.assertEqual(stored.value, [1, 2, 3])
            finally:
                store.close()
            with TrackSpool(directory=scratch) as spool:
                marker = spool.add('read-1', {'sequence': 'CCCTAA', 'text': '</script>'})
                destination = self.root/'report.html'
                spool.publish(destination, 'before'+marker+'after')
            text = destination.read_text()
            self.assertIn('CCCTAA', text)
            self.assertIn('\\u003c/script>', text)
            self.assertTrue(text.endswith('after'))
        self.assertEqual(list(scratch.iterdir()), [])

    def test_cancelled_publication_preserves_previous_report_and_cleans_temp(self):
        scratch = report_scratch_directory(self.root/'results')
        destination = self.root/'report.html'
        destination.write_text('previous complete report')
        cancel = [False]
        def check():
            if cancel[0]:
                raise WorkflowCancelled()
        with TrackSpool(check, directory=scratch) as spool:
            marker = spool.add('read-1', dict(sequence='A'*10000))
            cancel[0] = True
            with self.assertRaises(WorkflowCancelled):
                spool.publish(destination, marker)
        self.assertEqual(destination.read_text(), 'previous complete report')
        self.assertFalse(list(self.root.glob('report.html.*.tmp')))
        self.assertFalse(list(scratch.iterdir()))

    def test_excel_streams_xml_to_run_disk_and_cleans_after_save_or_cancel(self):
        from openpyxl import Workbook, load_workbook
        from dorado_workflow.reports.exports.workbook_io import (
            configure_sheet_scratch, close_streaming_workbook, save_cancellable)
        scratch = report_scratch_directory(self.root/'results')
        for cancel in (False, True):
            book = Workbook(write_only=True)
            sheet = book.create_sheet('Reads')
            configure_sheet_scratch(sheet, scratch)
            def check():
                if cancel:
                    raise WorkflowCancelled()
            with patch.object(tempfile, 'tempdir', str(self.root/'missing-system-tmp')):
                sheet.append(['read', 123])
                xml = Path(sheet._writer.out)
                self.assertEqual(xml.parent, scratch)
                stream = io.BytesIO()
                try:
                    if cancel:
                        with self.assertRaises(WorkflowCancelled):
                            save_cancellable(book, stream, check)
                    else:
                        save_cancellable(book, stream, check)
                        stream.seek(0)
                        restored = load_workbook(stream, read_only=True)
                        self.assertEqual(next(restored['Reads'].values), ('read', 123))
                        restored.close()
                finally:
                    close_streaming_workbook(book)
            self.assertFalse(xml.exists())

    def test_archive_and_loose_summaries_give_identical_filter_results(self):
        nanotel = self.root/'results/nanotel'
        nanotel.mkdir(parents=True)
        path = nanotel/'barcode01_summary.csv'
        path.write_text('sequence_ID,Serial,sequence_length,telo_density_mismatch,Telomere_start_mismatch,Telomere_length_mismatch\n'
                        'long,1,5000,0.95,10,2000\nshort,2,3000,0.90,10,1500\nlow,3,2000,0.10,10,500\n')
        expected = process_nanotel_barcode(path, .75, 150, 134, 0)
        archive = nanotel.parent/'supporting_data/source_data.zip'
        archive.parent.mkdir()
        member = path.relative_to(nanotel.parent).as_posix()
        with zipfile.ZipFile(archive, 'w') as book:
            book.write(path, member)
        path.unlink()
        discovered = find_nanotel_summary_files(nanotel)
        self.assertEqual(len(discovered), 1)
        self.assertIsInstance(discovered[0], ArchivedSource)
        self.assertEqual(process_nanotel_barcode(discovered[0], .75, 150, 134, 0), expected)

    def test_sequence_lookup_never_walks_project(self):
        from dorado_workflow.reports.reads.density import saved_read_sequence
        reads = self.root/'barcode01/reads'
        reads.mkdir(parents=True)
        (reads/'read1.fasta').write_text('>example\nCCCTAA\n')
        with patch('dorado_workflow.reports.storage.saved_sources.source_folders', side_effect=AssertionError('per-read project scan')):
            for _ in range(1000):
                self.assertEqual(saved_read_sequence(reads.parent, 1, 'example', 6), 'CCCTAA')
            self.assertIsNone(saved_read_sequence(reads.parent, 1, 'wrong-read', 6))

    def test_report_failure_preserves_scientific_success_and_cancellation(self):
        from types import SimpleNamespace
        from dorado_workflow.utils.logger import WorkflowLogger
        from dorado_workflow.operators.workflow_operator import WorkflowOperator
        from dorado_workflow.processors.base import ProcessorResult
        messages = []
        logger = WorkflowLogger(self.root/'run.log', log_callback=messages.append)
        def close_logger():
            for handler in list(logger.logger.handlers):
                handler.close()
                logger.logger.removeHandler(handler)
        self.addCleanup(close_logger)
        analysis = ProcessorResult(True)
        operator = WorkflowOperator.__new__(WorkflowOperator)
        operator.context = SimpleNamespace(logger=logger, config_manager=SimpleNamespace(
            get_post_analysis_params=lambda: {}, get_nanotel_params=lambda: {}),
            command_executor=SimpleNamespace(check_cancelled=lambda: None),
            path_manager=SimpleNamespace(get_results_dir_path=lambda: self.root/'results',
                                         get_nanotel_output_dir_path=lambda: self.root/'results/nanotel'))
        operator.results = {}
        operator.post_analyzer = object()
        operator._run_step = lambda *args, **kwargs: analysis
        with patch('dorado_workflow.operators.report_publication.publish_run_report',
                   side_effect=OSError(28, 'No space left on device')):
            self.assertIs(operator.run_post_analysis(), analysis)
        self.assertFalse(operator.results['report'].success)
        self.assertFalse(any('Traceback' in message for message in messages))
        self.assertIn('Traceback', (self.root/'run.log').read_text())
        with patch('dorado_workflow.operators.report_publication.publish_run_report',
                   side_effect=WorkflowCancelled()):
            with self.assertRaises(WorkflowCancelled):
                operator.run_post_analysis()

    def test_linked_barcode_and_upward_cycle_do_not_mix_siblings(self):
        from dorado_workflow.utils.input_files import input_files
        real = self.root/'real'
        real.mkdir()
        (real/'read.fastq').write_text('@r\nCCCTAA\n+\nIIIIII\n')
        inputs = self.root/'input'
        inputs.mkdir()
        other = inputs/'barcode02'
        other.mkdir()
        (other/'other.fastq').write_text('@other\nTTAGGG\n+\nIIIIII\n')
        try:
            (inputs/'barcode01').symlink_to(real, target_is_directory=True)
            (real/'loop').symlink_to(inputs, target_is_directory=True)
            (real/'alias.fastq').symlink_to(real/'read.fastq')
        except OSError as error:
            self.skipTest(f'This account cannot create symlinks: {error}')
        files = list(input_files(inputs/'barcode01', ('*.fastq',)))
        self.assertEqual(len(files), 1)
        self.assertEqual(files[0].parent.name, 'barcode01')
        self.assertEqual(len(list(input_files(inputs, ('*.fastq',)))), 2)

    def test_summary_export_failure_is_separate_from_analysis_failure(self):
        from dorado_workflow.main import setup_context
        from dorado_workflow.processors.post_analyzer import PostAnalyzer
        context = setup_context('summary', str(self.root))
        context.config_manager.update_nanotel_params({'summary_only': True})
        def close_logger():
            for handler in list(context.logger.logger.handlers):
                handler.close()
                context.logger.logger.removeHandler(handler)
        self.addCleanup(close_logger)
        analyzer = PostAnalyzer(context)
        # Simulate a completed scientific subprocess, then fail only the export.
        with patch.object(analyzer, 'validate_inputs', return_value=True), \
             patch.object(context.command_executor, 'execute'), \
             patch.object(analyzer, '_collect_statistics', return_value={'completed': 1}), \
             patch.object(analyzer, '_create_nanotel_summary_workbook', side_effect=OSError(28, 'No space left on device')):
            result = analyzer.execute(run_filtration=True, run_mapping=False, run_methylation=False)
        self.assertTrue(result.success)
        self.assertIn('No space left', result.get_statistic('report_export_error'))
        self.assertIsNone(result.get_output('nanotel_summary_workbook'))


if __name__ == '__main__':
    unittest.main(verbosity=2)
