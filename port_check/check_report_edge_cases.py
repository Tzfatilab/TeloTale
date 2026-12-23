"""Edge cases for report source indexing, sequence lookup and failed exports."""
import gzip
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'dorado_gui')]
from dorado_workflow.reports.storage.saved_sources import source_folders, referenced_details
from dorado_workflow.reports.reads.density import saved_read_sequence
from dorado_workflow.reports.storage.html_stream import TrackSpool


class ReportEdgeCases(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.nanotel = self.root/'results/nanotel'
        self.nanotel.mkdir(parents=True)

    def manifest(self, value, text=None):
        path = self.nanotel/'report_sources.json'
        path.write_text(json.dumps(value) if text is None else text, encoding='utf-8')
        return path

    def test_direct_legacy_fasta_is_in_source_index(self):
        folder = self.nanotel/'barcode01'
        folder.mkdir()
        (folder/'barcode01_read1.fasta').write_text('>read-1\nCCCTAA\n')
        self.assertEqual(source_folders(self.nanotel).get('barcode01'), folder)
        self.assertEqual(saved_read_sequence(folder, 1, 'read-1', 6), 'CCCTAA')

    def test_manifest_replacement_with_same_size_and_timestamp_is_fresh(self):
        a, b = self.root/'original_a', self.root/'original_b'
        a.mkdir(); b.mkdir()
        path = self.manifest({'barcode01': str(a)})
        stamp = path.stat()
        self.assertEqual(source_folders(self.nanotel)['barcode01'], a)
        self.manifest({'barcode01': str(b)})
        self.assertEqual(path.stat().st_size, stamp.st_size)
        os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        self.assertEqual(source_folders(self.nanotel)['barcode01'], b)

    def test_empty_local_reads_folder_does_not_hide_original_details(self):
        original = self.root/'original/barcode01'
        (original/'reads').mkdir(parents=True)
        (original/'reads/read1.fasta').write_text('>read-1\nCCCTAA\n')
        (self.nanotel/'barcode01/reads').mkdir(parents=True)
        self.manifest({'barcode01': str(original)})
        self.assertEqual(source_folders(self.nanotel)['barcode01'], original)

    def test_plot_only_local_folder_does_not_hide_reanalysis_sources(self):
        original=self.root/'original/barcode01';original.mkdir(parents=True)
        local=self.nanotel/'barcode01/report_details';local.mkdir(parents=True)
        (local/'barcode01_telomere_histogram.plotly.json').write_text('{}')
        self.manifest({'barcode01':str(original)})
        self.assertEqual(source_folders(self.nanotel)['barcode01'],original)

    def test_conflicting_local_barcode_folders_are_rejected(self):
        for folder in (self.nanotel/'barcode01', self.nanotel.parent/'supporting_data/barcode01'):
            (folder/'reads').mkdir(parents=True)
            (folder/'reads/read1.fasta').write_text('>read-1\nCCCTAA\n')
        with self.assertRaisesRegex(ValueError, '[Dd]uplicate|[Cc]onflict|[Aa]mbiguous'):
            source_folders(self.nanotel)

    def test_moved_project_uses_local_details_over_stale_absolute_path(self):
        local = self.nanotel.parent/'supporting_data/barcode01'
        (local/'reads').mkdir(parents=True)
        (local/'reads/read1.fasta').write_text('>read-1\nCCCTAA\n')
        self.manifest({'barcode01': str(self.root/'no-longer-here/barcode01')})
        self.assertEqual(source_folders(self.nanotel)['barcode01'], local)

    def test_missing_original_details_fail_explicitly(self):
        missing = self.root/'missing/barcode01'
        self.manifest({'barcode01': str(missing)})
        with self.assertRaisesRegex(FileNotFoundError, 'unavailable'):
            list(referenced_details(self.nanotel))

    def test_summary_import_survives_missing_optional_original_details(self):
        from dorado_workflow.reports.interactive.importers import import_results
        reports=self.nanotel.parent/'reports';reports.mkdir()
        (reports/'post_analysis_config.json').write_text(json.dumps({'nanotel_analysis':{'summary_only':True,'max_mismatch':1}}))
        (self.nanotel/'barcode01_summary.csv').write_text(
            'sequence_ID,Serial,sequence_length,telo_density_mismatch,Telomere_start_mismatch,Telomere_length_mismatch\n'
            'read-1,1,5000,0.95,10,2000\n')
        self.manifest({'barcode01':str(self.root/'missing/barcode01')})
        run=import_results(self.nanotel.parent)
        self.assertEqual(len(run.barcodes),1)
        self.assertEqual(len(run.barcodes[0].reads),1)
        self.assertTrue(any('unavailable' in warning for warning in run.warnings))

    def test_duplicate_json_barcodes_are_rejected(self):
        text = '{"barcode01": "first", "barcode01": "second"}'
        self.manifest(None, text)
        with self.assertRaisesRegex(ValueError, '[Dd]uplicate'):
            source_folders(self.nanotel)

    def test_invalid_manifest_schema_has_clear_error(self):
        for value in ([], {'barcode01': None}, {'barcode01': ''}, {'barcode01': 5}):
            with self.subTest(value=value):
                self.manifest(value)
                with self.assertRaisesRegex(ValueError, '[Ss]ource|[Mm]anifest|[Rr]eference'):
                    source_folders(self.nanotel)

    def test_archived_bom_manifest_is_read_without_extraction(self):
        archive = self.nanotel.parent/'supporting_data/source_data.zip'
        archive.parent.mkdir()
        original = self.root/'original/barcode01'
        original.mkdir(parents=True)
        with zipfile.ZipFile(archive, 'w') as book:
            book.writestr('nanotel/report_sources.json', '\ufeff'+json.dumps({'barcode01':str(original)}))
        self.assertEqual(source_folders(self.nanotel)['barcode01'], original)
        self.assertFalse((self.nanotel/'report_sources.json').exists())

    def test_relative_manifest_path_is_relative_to_manifest_not_cwd(self):
        original = self.nanotel.parent/'external/barcode01'
        original.mkdir(parents=True)
        self.manifest({'barcode01': '../external/barcode01'})
        self.assertEqual(source_folders(self.nanotel)['barcode01'], original.resolve())

    def test_bad_fasta_and_invalid_identifiers_remain_unavailable(self):
        folder = self.root/'barcode01'
        folder.mkdir()
        fasta = folder/'read1.fasta'
        for text in ('>\nCCCTAA\n', '>other\nCCCTAA\n', '>read-1\nCCCTA\n', '>read-1\nCCCTAA\n>other\nA\n'):
            with self.subTest(text=text):
                fasta.write_text(text)
                self.assertIsNone(saved_read_sequence(folder, 1, 'read-1', 6))
        fasta.write_text('>read-1\nCCCTAA\n')
        for serial in (float('inf'), float('nan'), 1.5, True, -1, 0):
            with self.subTest(serial=serial):
                self.assertIsNone(saved_read_sequence(folder, serial, 'read-1', 6))
        for header in ('', ' ', None):
            with self.subTest(header=header):
                self.assertIsNone(saved_read_sequence(folder, 1, header, 6))

    def test_corrupt_gzip_can_fall_back_to_valid_plain_fasta(self):
        folder=self.root/'barcode01';folder.mkdir()
        # Valid gzip header followed by invalid deflate data raises zlib.error.
        (folder/'read1.fasta.gz').write_bytes(b'\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff\x07garbage')
        (folder/'read1.fasta').write_text('>read-1\nCCCTAA\n')
        self.assertEqual(saved_read_sequence(folder, 1, 'read-1', 6), 'CCCTAA')

    def test_unreadable_fasta_stat_remains_unavailable(self):
        with patch.object(Path,'is_file',side_effect=PermissionError('file inaccessible')):
            self.assertIsNone(saved_read_sequence(self.root,1,'read-1',6))

    def test_spool_invalid_markers_preserve_previous_report(self):
        destination=self.root/'report.html';destination.write_text('previous')
        for invalid in ('<!--nanotel-track:3-->', '<!--nanotel-track:0--><!--nanotel-track:0-->', 'no marker'):
            with self.subTest(invalid=invalid):
                with TrackSpool(directory=self.root) as spool:
                    spool.add('read-1', {'sequence':'CCCTAA'})
                    with self.assertRaises(ValueError):
                        spool.publish(destination,invalid)
                self.assertEqual(destination.read_text(),'previous')
                self.assertFalse(list(self.root.glob('report.html.*.tmp')))

    def test_spool_rename_failure_preserves_old_report_and_cleans_temp(self):
        destination=self.root/'report.html';destination.write_text('previous')
        with TrackSpool(directory=self.root) as spool:
            marker=spool.add('read-1', {'sequence':'CCCTAA'})
            with patch('dorado_workflow.reports.storage.html_stream.os.replace',side_effect=PermissionError('file open in another program')):
                with self.assertRaises(PermissionError):
                    spool.publish(destination,marker)
        self.assertEqual(destination.read_text(),'previous')
        self.assertFalse(list(self.root.glob('report.html.*.tmp')))

    def test_empty_project_cannot_replace_existing_report_with_empty_dashboard(self):
        from types import SimpleNamespace
        from dorado_workflow.operators.report_publication import rebuild_reports
        destination=self.nanotel/'previous.html';destination.write_text('previous complete report')
        with patch('dorado_workflow.operators.report_publication.import_results',return_value=SimpleNamespace(barcodes=[])), \
             patch('dorado_workflow.reports.exports.barcode_summary_pdf.validate_pdf_dependencies'):
            with self.assertRaisesRegex(FileNotFoundError,'No saved NanoTel barcode'):
                rebuild_reports(self.root)
        self.assertEqual(destination.read_text(),'previous complete report')

    def test_worksheet_start_failure_does_not_leak_xml_or_mask_error(self):
        from openpyxl import Workbook
        from dorado_workflow.reports.exports.workbook_io import configure_sheet_scratch, close_streaming_workbook
        book=Workbook(write_only=True);sheet=book.create_sheet('Reads')
        with patch('openpyxl.worksheet._writer.WorksheetWriter',side_effect=OSError(28,'No space left on device')):
            configure_sheet_scratch(sheet,self.root)
            with self.assertRaisesRegex(OSError,'No space'):
                sheet.append(['value'])
        close_streaming_workbook(book)
        self.assertFalse(list(self.root.glob('worksheet-*.xml')))

    def test_worksheet_header_write_failure_closes_generator_and_cleans_xml(self):
        from openpyxl import Workbook
        from dorado_workflow.reports.exports.workbook_io import configure_sheet_scratch, close_streaming_workbook
        book=Workbook(write_only=True);sheet=book.create_sheet('Reads')
        configure_sheet_scratch(sheet,self.root)
        with patch('openpyxl.worksheet._writer.WorksheetWriter.write_top',side_effect=OSError(28,'No space left on device')):
            with self.assertRaisesRegex(OSError,'No space'):
                sheet.append(['value'])
        close_streaming_workbook(book)
        self.assertFalse(list(self.root.glob('worksheet-*.xml')))

    def test_same_input_cannot_be_assigned_to_two_barcodes(self):
        from dorado_workflow.utils.input_files import input_files
        real=self.root/'real';real.mkdir()
        (real/'reads.fastq').write_text('@r\nCCCTAA\n+\nIIIIII\n')
        inputs=self.root/'input';inputs.mkdir()
        try:
            (inputs/'barcode01').symlink_to(real,target_is_directory=True)
            (inputs/'barcode02').symlink_to(real,target_is_directory=True)
        except OSError as error:
            self.skipTest(f'Symlink creation unavailable: {error}')
        with self.assertRaisesRegex(ValueError,'barcode01.*barcode02|barcode02.*barcode01'):
            list(input_files(inputs,('*.fastq',)))

    def test_unreadable_gui_input_is_reported_as_validation_error(self):
        from core.validators import validate_input_directories
        folder=self.root/'input';folder.mkdir()
        with patch('dorado_workflow.utils.input_files.input_files',side_effect=PermissionError('Cannot read folder')):
            errors=validate_input_directories(None,str(folder),None)
        self.assertEqual(len(errors),1)
        self.assertIn('Cannot read',errors[0])


if __name__=='__main__':
    unittest.main(verbosity=2)
