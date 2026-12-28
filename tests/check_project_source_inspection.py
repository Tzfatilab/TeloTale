"""Project discovery keeps source precedence and legacy metadata compatibility."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

from openpyxl import Workbook

ROOT = Path(__file__).resolve().parents[1]
from telotale.workflow.stages.project_sources import ProjectSources


class ProjectSourceInspectionChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        # resolve(): on macOS the temporary folder /var/... is a link to /private/var/...
        self.root = Path(temporary.name).resolve() / 'Run with spaces'
        self.results = self.root / 'results'
        self.nanotel = self.results / 'nanotel'
        self.nanotel.mkdir(parents=True)
        self.reports = self.results / 'reports'
        self.reports.mkdir()
        self.params = {'max_mismatch': 1, 'tvr_patterns': [], 'telomere_pattern': 'CCCTAA'}

    def native_summary(self, folder=None):
        path = (folder or self.nanotel) / 'barcode01_summary.csv'
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('sequence_ID,length\nread-one,5000\n')
        return path

    def config(self, organism='human', **extra):
        settings = dict(nanotel_analysis=self.params, organism=organism, **extra)
        path = self.reports / 'post_analysis_config.json'
        path.write_text(json.dumps(settings), encoding='utf-8-sig')
        return settings

    def workbook(self, *, settings=None, organism='mouse', hidden=True, extra_plain=False):
        path = self.results / 'nanotel_results.xlsx'
        book = Workbook()
        sheet = book.active
        sheet.title = '_source_barcode01' if hidden else 'barcode01'
        sheet.append(['sequence_ID', 'length'])
        sheet.append(['read-one', 5000])
        if extra_plain:
            plain = book.create_sheet('barcode02')
            plain.append(['sequence_ID', 'length'])
            plain.append(['read-two', 6000])
        book.create_sheet('_source_filtered_barcode03').append(['sequence_ID', 'length'])
        if settings is not None:
            metadata = book.create_sheet('_source_Run metadata' if hidden else 'Run metadata')
            metadata.append(['Field', 'Part', 'Value'])
            encoded = json.dumps(settings)
            midpoint = len(encoded) // 2
            # Stored parts may be out of order; discovery must reconstruct them.
            metadata.append(['settings', 2, encoded[midpoint:]])
            metadata.append(['settings', 1, encoded[:midpoint]])
            metadata.append(['organism', 1, json.dumps(organism)])
        book.save(path)
        book.close()
        return path

    def test_accepts_project_or_results_directory(self):
        self.native_summary()
        self.config()
        for directory in (self.root, self.results):
            with self.subTest(directory=directory):
                source = ProjectSources.inspect(directory)
                self.assertEqual(source.root, self.root.resolve())
                self.assertEqual(source.results, self.results.resolve())
        with self.assertRaisesRegex(ValueError, 'Choose an existing project'):
            ProjectSources.inspect(self.root / 'missing')

    def test_native_summary_and_config_precede_workbook_and_snapshot(self):
        native = self.native_summary()
        config = self.config(marker='configuration')
        self.workbook(settings={'nanotel_analysis': dict(self.params, max_mismatch=0)})
        snapshot = {'nanotel_analysis': dict(self.params, max_mismatch=2), 'organism': 'zebrafish'}
        (self.reports / 'nanotel_source_settings.json').write_text(json.dumps(snapshot))
        source = ProjectSources.inspect(self.root)
        self.assertEqual(source.summaries, {'barcode01': native})
        self.assertEqual(source.settings, config)
        self.assertEqual(source.organism, 'human')

    def test_snapshot_settings_and_organism_precede_workbook_metadata(self):
        self.native_summary()
        snapshot = {'nanotel_analysis': dict(self.params, max_mismatch=2), 'organism': 'zebra fish'}
        (self.reports / 'nanotel_source_settings.json').write_text(json.dumps(snapshot))
        self.workbook(settings={'nanotel_analysis': self.params})
        source = ProjectSources.inspect(self.results)
        self.assertEqual(source.params, snapshot['nanotel_analysis'])
        self.assertEqual(source.organism, 'zebrafish')

    def test_chunked_workbook_metadata_and_hidden_source_rules(self):
        settings = {'nanotel_analysis': self.params, 'note': 'retained original settings'}
        path = self.workbook(settings=settings, extra_plain=True)
        source = ProjectSources.inspect(self.root)
        self.assertEqual(source.workbook, path)
        self.assertEqual(source.settings, settings)
        self.assertEqual(source.summaries, {'barcode01': '_source_barcode01'})
        self.assertEqual(source.organism, 'mouse')

    def test_legacy_plain_barcode_sheets_remain_sources(self):
        self.workbook(settings={'nanotel_analysis': self.params}, hidden=False, extra_plain=True)
        source = ProjectSources.inspect(self.root)
        self.assertEqual(source.summaries, {'barcode01': 'barcode01', 'barcode02': 'barcode02'})

    def test_duplicate_native_summaries_are_rejected(self):
        self.native_summary()
        self.native_summary(self.nanotel / 'nested')
        self.config()
        with self.assertRaisesRegex(ValueError, 'Duplicate NanoTel source summaries: barcode01'):
            ProjectSources.inspect(self.root)

    def test_missing_populations_and_missing_detection_settings_are_rejected(self):
        self.config()
        (self.nanotel / 'filtered_summarybarcode01.csv').write_text('sequence_ID\nread-one\n')
        with self.assertRaisesRegex(ValueError, 'No original before-filter NanoTel summaries'):
            ProjectSources.inspect(self.root)
        self.native_summary()
        (self.reports / 'post_analysis_config.json').write_text('{"nanotel_analysis": {}}')
        with self.assertRaisesRegex(ValueError, 'Original NanoTel settings are missing'):
            ProjectSources.inspect(self.root)

    def test_log_fallback_ignores_detector_logs_and_ambiguous_organisms(self):
        self.native_summary()
        self.config(organism=None)
        logs = self.results / 'logs'
        logs.mkdir()
        (logs / 'nanotel_barcode01.log').write_text(' - INFO - Organism: mouse\n')
        run_log = logs / 'run.log'
        for contents, expected in (
                (' - INFO - Organism: Fish\n - INFO - Organism: zebra fish\n', 'zebrafish'),
                (' - INFO - Organism: human\n - INFO - Organism: mouse\n', ''),
                ('unrelated log entry\n', '')):
            with self.subTest(expected=expected):
                run_log.write_text(contents)
                self.assertEqual(ProjectSources.inspect(self.root).organism, expected)

    def test_custom_references_are_accepted_and_unknown_organisms_are_rejected(self):
        self.native_summary()
        self.config(organism=' Reference_Custom_1 ')
        self.assertEqual(ProjectSources.inspect(self.root).organism, 'reference_custom_1')
        self.config(organism='unknown')
        with self.assertRaisesRegex(ValueError, 'unsupported organism: unknown'):
            ProjectSources.inspect(self.root)


if __name__ == '__main__':
    unittest.main()
