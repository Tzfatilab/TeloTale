"""Source restoration preserves original evidence and cleans up failed writes."""
import csv
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch
from zipfile import ZipFile

from openpyxl import Workbook, load_workbook
from openpyxl.worksheet._writer import ALL_TEMP_FILES

ROOT = Path(__file__).resolve().parents[1]
from telotale.workflow.stages.project_sources import ProjectSources
from telotale.storage.source_archive import ArchivedSource
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class ProjectSourceRestoreChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.results = self.root / 'original/results'
        self.nanotel = self.results / 'nanotel'
        self.nanotel.mkdir(parents=True)
        self.output = self.root / 'restored/results'
        self.target = self.output / 'nanotel'
        self.destination = self.output / 'reports/post_analysis_sources/nanotel_summary.xlsx'
        self.current_params = {'min_read_length': 3000}
        self.context = SimpleNamespace(
            logger=Mock(),
            path_manager=SimpleNamespace(
                get_nanotel_output_dir_path=lambda: self.target,
                get_results_dir_path=lambda: self.output,
                get_post_analysis_dir_path=lambda: self.output),
            config_manager=SimpleNamespace(
                get_nanotel_params=lambda: self.current_params,
                get_current_organism=lambda: 'mouse'))
        self.summary = self.nanotel / 'barcode01_summary.csv'
        self.summary.write_text('sequence_ID,length\nread-one,5000\n')
        self.settings = {'nanotel_analysis': {'include_km': False}, 'note': 'x' * 31000}
        self.source = ProjectSources(self.results.parent, self.results,
                                     {'barcode01': self.summary}, None, self.settings, 'human')
        self.scratch_before = set(ALL_TEMP_FILES)
        self.addCleanup(self.assert_scratch_clean)

    def assert_scratch_clean(self):
        self.assertEqual(set(ALL_TEMP_FILES), self.scratch_before)

    def evidence(self):
        book = load_workbook(self.destination, read_only=True, data_only=False)
        self.addCleanup(book.close)
        return book

    def make_workbook(self, rows=1):
        path = self.results / 'nanotel_results.xlsx'
        book = Workbook()
        book.active.title = '_source_barcode01'
        book.active.append(['sequence_ID', 'length'])
        book.active.append(['read-one', 5000])
        motifs = book.create_sheet('_source_Read motifs')
        motifs.append(['Read', 'Motif'])
        for index in range(rows):
            motifs.append([index, '=CCCTAA'])
            motifs.cell(motifs.max_row, 2).data_type = 's'
        for name in ('_source_filtered_barcode01', 'Summary', 'KM by barcode', 'km_barcode01'):
            book.create_sheet(name).append(['old data'])
        facts = book.create_sheet('_source_NanoTel analysis facts')
        facts.append(['Barcode', 'Source field', 'Value'])
        facts.append(['barcode01', 'canonical_call.length', 1234])
        facts.append(['barcode01', 'km_events', 7])
        book.save(path)
        book.close()
        return path

    def test_native_sources_keep_details_as_references_and_retain_logs(self):
        details = self.nanotel / 'barcode01'
        details.mkdir()
        (details / 'read1_sequence.fasta').write_text('>read-one\nCCCTAA\n')
        analysis = self.nanotel / 'barcode01_analysis.json'
        analysis.write_text('{"barcode":"barcode01"}')
        logs = self.results / 'logs'
        logs.mkdir()
        (logs / 'nanotel_barcode01.log').write_text('original detector counts')
        self.source.restore(self.context, lambda: None)
        self.assertEqual((self.target / self.summary.name).read_bytes(), self.summary.read_bytes())
        self.assertEqual((self.target / analysis.name).read_bytes(), analysis.read_bytes())
        references = json.loads((self.target / 'report_sources.json').read_text())
        self.assertEqual(references, {'barcode01': str(details.resolve())})
        self.assertFalse((self.target / 'barcode01').exists())
        self.assertEqual((self.output / 'logs/nanotel_barcode01.log').read_text(), 'original detector counts')

    def test_archived_summary_and_analysis_are_extracted_without_other_members(self):
        archive = self.results / 'supporting_data/source_data.zip'
        archive.parent.mkdir()
        with ZipFile(archive, 'w') as saved:
            saved.writestr('nanotel/barcode01_summary.csv', self.summary.read_bytes())
            saved.writestr('nanotel/barcode01_analysis.json', '{"barcode":"barcode01"}')
            saved.writestr('nanotel/filtered_summarybarcode01.csv', 'old filtered data')
        self.source.summaries['barcode01'] = ArchivedSource(archive, 'nanotel/barcode01_summary.csv')
        self.summary.unlink()
        self.source.restore(self.context, lambda: None)
        self.assertIn('read-one', (self.target / self.summary.name).read_text())
        self.assertEqual(json.loads((self.target / 'barcode01_analysis.json').read_text())['barcode'], 'barcode01')
        self.assertFalse((self.target / 'filtered_summarybarcode01.csv').exists())

    def check_workbook_sources(self, include_km):
        self.source.workbook = self.make_workbook()
        self.source.summaries = {'barcode01': '_source_barcode01'}
        self.settings['nanotel_analysis']['include_km'] = include_km
        for name in ('km_barcode_statistics.csv', 'km_run_statistics.csv'):
            (self.nanotel / name).write_text('original KM')
        self.source.restore(self.context, lambda: None)
        with (self.target / self.summary.name).open(newline='') as stream:
            self.assertEqual(list(csv.reader(stream)), [['sequence_ID', 'length'], ['read-one', '5000']])
        book = self.evidence()
        self.assertEqual(list(book['_source_Read motifs'].values)[1], (0, '=CCCTAA'))
        self.assertEqual(list(book['_source_Read motifs'].rows)[1][1].data_type, 's')
        self.assertNotIn('_source_filtered_barcode01', book.sheetnames)
        self.assertNotIn('_source_Summary', book.sheetnames)
        self.assertEqual('_source_KM by barcode' in book.sheetnames, include_km)
        self.assertEqual('_source_km_barcode01' in book.sheetnames, include_km)
        facts = list(book['_source_NanoTel analysis facts'].values)
        self.assertEqual(('barcode01', 'km_events', 7) in facts, include_km)
        self.assertIn(('barcode01', 'canonical_call.length', 1234), facts)
        parts = {}
        for key, part, value in list(book['_source_Run metadata'].values)[1:]:
            self.assertLessEqual(len(value), 30000)
            parts.setdefault(key, []).append((part, value))
        metadata = {key: json.loads(''.join(value for _, value in sorted(chunks)))
                    for key, chunks in parts.items()}
        self.assertEqual(metadata['settings']['nanotel_analysis'], self.current_params)
        self.assertEqual(metadata['settings']['note'], self.settings['note'])
        self.assertEqual(metadata['organism'], 'human')
        self.assertEqual(self.settings['nanotel_analysis'], {'include_km': include_km})
        for sheet in book:
            self.assertEqual(sheet.sheet_state, 'hidden' if sheet.title.startswith('_source_') else 'visible')
        self.assertEqual((self.target / 'km_run_statistics.csv').exists(), include_km)

    def test_workbook_sources_without_km(self):
        self.check_workbook_sources(False)

    def test_workbook_sources_with_km(self):
        self.check_workbook_sources(True)

    def test_analysis_facts_fall_back_to_report_workbook(self):
        self.make_workbook()
        self.source.organism = None
        self.source.restore(self.context, lambda: None)
        book = self.evidence()
        self.assertEqual(list(book['_source_NanoTel analysis facts'].values), [
            ('Barcode', 'Source field', 'Value'), ('barcode01', 'canonical_call.length', 1234)])
        self.assertIn(('organism', 1, '"mouse"'), list(book['_source_Run metadata'].values))

    def test_cancellation_while_copying_evidence_closes_workbooks(self):
        self.source.workbook = self.make_workbook(rows=300)
        checks = 0
        def cancel_during_rows():
            nonlocal checks
            checks += 1
            if checks == 2:
                raise WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):
            self.source.restore(self.context, cancel_during_rows)
        self.assertFalse(self.destination.exists())
        self.source.workbook.unlink()  # Windows refuses this if its read handle remains open.

    def test_failed_save_keeps_previous_workbook_and_removes_temporary_file(self):
        self.source.workbook = self.make_workbook()
        self.destination.parent.mkdir(parents=True)
        self.destination.write_bytes(b'previous completed workbook')
        def fail_save(book, stream, check_cancelled):
            stream.write(b'partial workbook')
            raise OSError('simulated disk error')
        with patch('telotale.storage.workbooks.save_cancellable', side_effect=fail_save):
            with self.assertRaisesRegex(OSError, 'simulated disk error'):
                self.source.restore(self.context, lambda: None)
        self.assertEqual(self.destination.read_bytes(), b'previous completed workbook')
        self.assertFalse(self.destination.with_suffix('.tmp.xlsx').exists())
        self.source.workbook.unlink()


if __name__ == '__main__':
    unittest.main()
