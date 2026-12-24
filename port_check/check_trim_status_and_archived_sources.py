"""CLI trimming state, archived NanoTel sources in mapping, and named methylation report regions."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest
import zipfile
from types import SimpleNamespace
from unittest.mock import Mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from dorado_workflow import main as cli
from dorado_workflow.post_analysis import mapping, methylation
from dorado_workflow.reports.storage.source_archive import ArchivedSource


class FakeConfig:
    def __init__(self, nanotel, basecalling=None, demuxing=None):
        self.nanotel = dict(nanotel)
        self.basecalling = basecalling or {}
        self.demuxing = demuxing or {}

    def get_nanotel_params(self):
        return dict(self.nanotel)

    def update_nanotel_params(self, values):
        self.nanotel.update(values)

    def get_basecalling_params(self):
        return self.basecalling

    def get_demuxing_params(self):
        return self.demuxing


def context_for(nanotel, **stages):
    return SimpleNamespace(config_manager=FakeConfig(nanotel, **stages), logger=Mock())


DEFAULTS = {'max_telomere_start': 50, 'max_edge_distance': 50, 'display_max_edge_distance': 50,
            'untrimmed_max_telomere_start': 134}


class TrimStatusChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)

    def config_file(self, **nanotel):
        path = Path(self.temp.name) / 'config.json'
        data = json.loads((ROOT / 'dorado_workflow/configs/default_config.json').read_text())
        data['nanotel'].update(nanotel)
        path.write_text(json.dumps(data))
        return str(path)

    def test_unknown_trim_state_is_refused_not_guessed(self):
        args = SimpleNamespace(trim_status=None, config=self.config_file(), input=None)
        with self.assertRaisesRegex(ValueError, '--trim-status'):
            cli._cli_trim_status(args)
        self.assertIsNone(cli._cli_trim_status(args, required=False)[0])

    def test_explicit_and_saved_trim_states(self):
        explicit = SimpleNamespace(trim_status='untrimmed', config=None, input=None)
        self.assertEqual(cli._cli_trim_status(explicit)[0], 'untrimmed')
        saved = SimpleNamespace(trim_status=None, config=self.config_file(input_trim_status='trimmed'), input=None)
        self.assertEqual(cli._cli_trim_status(saved)[0], 'trimmed')

    def test_untrimmed_uses_untrimmed_start_and_edge_distance(self):
        context = context_for(DEFAULTS)
        cli._apply_trim_status(context, 'untrimmed')
        params = context.config_manager.nanotel
        self.assertEqual((params['max_telomere_start'], params['max_edge_distance'], params['input_trim_status']),
                         (134, 134, 'untrimmed'))

    def test_trimmed_keeps_50_and_undoes_legacy_untrimmed_value(self):
        for start in (50, 134):
            context = context_for(dict(DEFAULTS, max_telomere_start=start))
            cli._apply_trim_status(context, 'trimmed')
            self.assertEqual(context.config_manager.nanotel['max_telomere_start'], 50)

    def test_pod5_trim_state_follows_both_dorado_stages(self):
        cases = [({}, {}, 'untrimmed'), ({'no_trim': False}, {}, 'trimmed'), ({}, {'no_trim': False}, 'trimmed')]
        for basecalling, demuxing, expected in cases:
            config = FakeConfig(DEFAULTS, basecalling, demuxing)
            self.assertEqual(cli._pod5_trim_status(config), expected)

    def run_cli(self, *arguments):
        return subprocess.run([sys.executable, '-m', 'dorado_workflow.main', *arguments], cwd=ROOT,
                              capture_output=True, text=True, timeout=120)

    def test_fastq_and_nanotel_offer_trim_status(self):
        for command in ('fastq', 'nanotel'):
            self.assertIn('--trim-status', self.run_cli(command, '--help').stdout)

    def test_fastq_without_trim_state_stops_before_creating_output(self):
        source = Path(self.temp.name) / 'barcode01'
        source.mkdir()
        (source / 'reads.fastq').write_text('@r\nACGT\n+\n!!!!\n')
        runs = Path(self.temp.name) / 'runs'
        result = self.run_cli('--config', self.config_file(), '--output-dir', str(runs),
                              'fastq', 'T', str(source), '--organism', 'human')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('--trim-status', result.stdout + result.stderr)
        self.assertFalse((runs / 'T').exists())


class ArchivedMappingSourceChecks(unittest.TestCase):
    """A finished run archives summaries; post-analysis mapping must still find them."""
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.results = Path(self.temp.name) / 'results'
        self.nanotel = self.results / 'nanotel'
        self.nanotel.mkdir(parents=True)
        support = self.results / 'supporting_data'
        support.mkdir()
        with zipfile.ZipFile(support / 'source_data.zip', 'w') as book:
            book.writestr('supporting_data/barcode01/barcode01_summary.csv', 'sequence_ID,telo_density\nr1,0.9\n')
            book.writestr('supporting_data/barcode01/barcode01_analysis.json',
                          json.dumps({'barcode': 'barcode01', 'analyzed_read_reverse_complemented': True}))
            book.writestr('supporting_data/barcode01/filtered_summaryBARCODE01.csv', 'sequence_ID\nold\n')
        # Post-analysis rewrites the retained summary on disk at the archived path.
        retained = support / 'barcode01' / 'filtered_summaryBARCODE01.csv'
        retained.parent.mkdir()
        retained.write_text('sequence_ID\nnew\n')
        self.retained = retained

    def test_archived_detection_summary_is_found(self):
        found = mapping.nanotel_source_files(self.nanotel, r'^barcode[0-9]+_summary\.csv$')
        self.assertEqual(len(found), 1)
        self.assertIsInstance(found[0], ArchivedSource)
        self.assertTrue(mapping._source_exists(found[0]))
        columns, rows = mapping.rtable.read_csv(found[0])
        self.assertEqual(rows[0]['sequence_ID'], 'r1')

    def test_disk_copy_shadows_archived_copy(self):
        found = mapping.nanotel_source_files(self.nanotel, r'filtered_summary.*\.csv$')
        self.assertEqual([Path(p) for p in found], [self.retained])
        self.assertIsInstance(found[0], Path)

    def test_disk_copy_in_requested_folder_wins_over_support_copy(self):
        inside = self.nanotel / 'barcode01' / 'filtered_summaryBARCODE01.csv'
        inside.parent.mkdir()
        inside.write_text('sequence_ID\nfresh\n')
        found = mapping.nanotel_source_files(self.nanotel, r'filtered_summary.*\.csv$')
        self.assertEqual([Path(p) for p in found], [inside])

    def test_hidden_appledouble_files_are_not_sources(self):
        # macOS writes "._" companions on exFAT/SMB drives; they are not CSV data.
        (self.retained.parent / ('._' + self.retained.name)).write_bytes(b'\x00\x05\x16\x07binary')
        found = mapping.nanotel_source_files(self.nanotel, r'filtered_summary.*\.csv$')
        self.assertEqual([Path(p) for p in found], [self.retained])

    def test_orientation_metadata_is_read_from_the_archive(self):
        summary = mapping.nanotel_source_files(self.nanotel, r'^barcode[0-9]+_summary\.csv$')[0]
        self.assertIs(mapping.mapping_read_orientation(summary), True)

    def test_orientation_from_disk_paths_is_unchanged(self):
        summary = self.nanotel / 'barcode02_summary.csv'
        summary.write_text('sequence_ID\nr\n')
        self.assertIsNone(mapping.mapping_read_orientation(str(summary)))
        (self.nanotel / 'barcode02_analysis.json').write_text(
            json.dumps({'barcode': 'barcode02', 'analyzed_read_reverse_complemented': False}))
        self.assertIs(mapping.mapping_read_orientation(str(summary)), False)
        self.assertIsNone(mapping.mapping_read_orientation(str(self.nanotel / 'other.csv')))


class MethylationReportChecks(unittest.TestCase):
    def test_each_statistics_block_names_its_chromosome_end(self):
        rows = [{'chromosome': 'chr10_Head', 'cell_line': 'barcode01', 'barcode': 'barcode01'},
                {'chromosome': 'chr10_Tail', 'cell_line': 'barcode01', 'barcode': 'barcode01'}]
        summary = [{'cell_line': 'barcode01', 'barcode': 'barcode01', 'chromosome': 'chr10_Head', 'strand': '+',
                    'total_sites': 571, 'mean_fraction_modified': 0.234, 'mean_coverage': 56.6},
                   {'cell_line': 'barcode01', 'barcode': 'barcode01', 'chromosome': 'chr10_Tail', 'strand': '-',
                    'total_sites': 267, 'mean_fraction_modified': 0.181, 'mean_coverage': 98.2}]
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'report.txt'
            methylation.generate_methylation_report(
                rows, summary, path, {'head_max_pos': 5000, 'tail_min_pos': 145000, 'reference_length': 150000})
            text = path.read_text()
        self.assertIn('barcode01 - barcode01 - chr10_Head (+) :', text)
        self.assertIn('barcode01 - barcode01 - chr10_Tail (-) :', text)


class ReanalysisMethylationChecks(unittest.TestCase):
    """Reanalysis reruns methylation exactly when the original run had it and it can run."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.fasta = Path(self.temp.name) / 'ref.fasta'
        self.fasta.write_text('>chr1_Head\nACGT\n')
        self.messages = []

    def decide(self, settings, mapping=True, references=None, modkit=True):
        from dorado_workflow.operators.reanalysis import _reanalysis_methylation
        config = {'paths': {'references': dict(references or {})}}

        class Manager:
            def __init__(self):
                self.config = config
            def get_current_organism(self):
                return 'human'
            def get_reference_path(self, organism):
                return config['paths']['references'][organism]

        context = SimpleNamespace(config_manager=Manager(), command_executor=SimpleNamespace(
            validate_tools=lambda tools: (modkit, [] if modkit else list(tools))))
        source = SimpleNamespace(settings=settings)
        return _reanalysis_methylation(source, context, mapping, self.messages.append), config

    def test_methylation_follows_the_original_run(self):
        with_methylation = {'run_methylation_analysis': True}
        self.assertTrue(self.decide(with_methylation, references={'human': str(self.fasta)})[0])
        self.assertIn('recalculated', self.messages[-1])
        self.assertFalse(self.decide({'run_methylation_analysis': False}, references={'human': str(self.fasta)})[0])
        self.assertFalse(self.decide({}, references={'human': str(self.fasta)})[0])
        # Methylation reads the refiltered alignments, so no mapping means no methylation.
        self.assertFalse(self.decide(with_methylation, mapping=False, references={'human': str(self.fasta)})[0])

    def test_missing_modkit_or_reference_skips_with_a_reason(self):
        with_methylation = {'run_methylation_analysis': True}
        self.assertFalse(self.decide(with_methylation, references={'human': str(self.fasta)}, modkit=False)[0])
        self.assertIn('modkit is not installed', self.messages[-1])
        self.assertFalse(self.decide(with_methylation, references={'human': '/missing/ref.fasta'})[0])
        self.assertIn('reference FASTA is not available', self.messages[-1])

    def test_saved_reference_wins_over_a_changed_registration(self):
        other = Path(self.temp.name) / 'other.fasta'
        other.write_text('>chrX\nACGT\n')
        settings = {'run_methylation_analysis': True, 'mapping_analysis': {'reference_path': str(self.fasta)}}
        run, config = self.decide(settings, references={'human': str(other)})
        self.assertTrue(run)
        self.assertEqual(config['paths']['references']['human'], str(self.fasta))
        # A saved path that no longer exists leaves the current registration.
        settings['mapping_analysis']['reference_path'] = '/missing/original.fasta'
        run, config = self.decide(settings, references={'human': str(other)})
        self.assertTrue(run)
        self.assertEqual(config['paths']['references']['human'], str(other))

    def test_saved_reference_replaces_a_removed_registration(self):
        settings = {'run_methylation_analysis': True, 'mapping_analysis': {'reference_path': str(self.fasta)}}
        run, config = self.decide(settings, references={})
        self.assertTrue(run)
        self.assertEqual(config['paths']['references']['human'], str(self.fasta))


if __name__ == '__main__':
    unittest.main()
