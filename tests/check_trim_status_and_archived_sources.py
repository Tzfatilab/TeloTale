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
from telotale.application import input_resolution
from telotale.analysis.post_analysis import mapping, methylation
from telotale.storage.source_archive import ArchivedSource


BARCODE01 = 'CACAAAGACACCGACAACTTTCTT'


def reads(count, barcode, seed=1, telomeric=True):
    """Synthetic telomeric reads, optionally still carrying adapter + barcode01 at the start."""
    import random
    rng = random.Random(seed)
    random_bases = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    out = []
    for _ in range(count):
        start = (random_bases(20) + BARCODE01 + random_bases(40)) if barcode else ''
        body = ('CCCTAA' * 60 if telomeric else random_bases(360)) + random_bases(1500)
        out.append(start + body)
    return out


def interleave(first, second):
    return [read for pair in zip(first, second) for read in pair]


def write_fastq(path, sequences):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w') as handle:
        for i, sequence in enumerate(sequences):
            handle.write(f'@r{i}\n{sequence}\n+\n{"5" * len(sequence)}\n')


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
        data = json.loads((ROOT / 'src/telotale/resources/configs/default_config.json').read_text())
        data['nanotel'].update(nanotel)
        path.write_text(json.dumps(data))
        return str(path)

    def test_unknown_trim_state_is_refused_not_guessed(self):
        args = SimpleNamespace(trim_status=None, config=self.config_file(), input=None)
        with self.assertRaisesRegex(ValueError, '--trim-status'):
            input_resolution.resolve_trim_status(args)
        self.assertIsNone(input_resolution.resolve_trim_status(args, required=False)[0])

    def test_explicit_and_saved_trim_states(self):
        explicit = SimpleNamespace(trim_status='untrimmed', config=None, input=None)
        self.assertEqual(input_resolution.resolve_trim_status(explicit)[0], 'untrimmed')
        saved = SimpleNamespace(trim_status=None, config=self.config_file(input_trim_status='trimmed'), input=None)
        self.assertEqual(input_resolution.resolve_trim_status(saved)[0], 'trimmed')

    def test_detection_is_used_when_trim_status_is_omitted(self):
        folder = Path(self.temp.name) / 'barcode01'
        write_fastq(folder / 'reads.fastq', reads(300, barcode=True))
        args = SimpleNamespace(trim_status=None, config=self.config_file(input_trim_status='trimmed'),
                               input=str(folder))
        trim, note = input_resolution.resolve_trim_status(args)
        self.assertEqual(trim, 'untrimmed')       # measured reads beat a saved default
        self.assertIn('Detected untrimmed', note)
        args.trim_status = 'trimmed'               # an explicit choice beats detection
        self.assertEqual(input_resolution.resolve_trim_status(args)[0], 'trimmed')

    def test_unclear_detection_falls_back_to_saved_value_or_stops(self):
        folder = Path(self.temp.name) / 'mixed'
        write_fastq(folder / 'reads.fastq', interleave(reads(150, barcode=True), reads(150, barcode=False, seed=2)))
        args = SimpleNamespace(trim_status=None, config=self.config_file(), input=str(folder))
        with self.assertRaisesRegex(ValueError, 'unclear.*--trim-status'):
            input_resolution.resolve_trim_status(args)
        args.config = self.config_file(input_trim_status='untrimmed')
        self.assertEqual(input_resolution.resolve_trim_status(args)[0], 'untrimmed')

    def test_untrimmed_uses_untrimmed_start_and_edge_distance(self):
        context = context_for(DEFAULTS)
        input_resolution.apply_trim_status(context, 'untrimmed')
        params = context.config_manager.nanotel
        self.assertEqual((params['max_telomere_start'], params['max_edge_distance'], params['input_trim_status']),
                         (134, 134, 'untrimmed'))

    def test_trimmed_keeps_50_and_undoes_legacy_untrimmed_value(self):
        for start in (50, 134):
            context = context_for(dict(DEFAULTS, max_telomere_start=start))
            input_resolution.apply_trim_status(context, 'trimmed')
            self.assertEqual(context.config_manager.nanotel['max_telomere_start'], 50)

    def test_pod5_trim_state_follows_both_dorado_stages(self):
        cases = [({}, {}, 'untrimmed'), ({'no_trim': False}, {}, 'trimmed'), ({}, {'no_trim': False}, 'trimmed')]
        for basecalling, demuxing, expected in cases:
            config = FakeConfig(DEFAULTS, basecalling, demuxing)
            self.assertEqual(input_resolution.pod5_trim_status(config), expected)

    def run_cli(self, *arguments):
        return subprocess.run([sys.executable, '-m', 'telotale.cli', *arguments], cwd=ROOT,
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


class TrimDetectionChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def detect(self, path):
        from telotale.analysis.inputs.trimming import detect_trim_status
        return detect_trim_status(path)

    def test_untrimmed_and_trimmed_fastq(self):
        write_fastq(self.root / 'u/barcode01/a.fastq', reads(300, barcode=True))
        write_fastq(self.root / 't/barcode01/a.fastq', reads(300, barcode=False))
        self.assertEqual(self.detect(self.root / 'u').status, 'untrimmed')
        self.assertEqual(self.detect(self.root / 't').status, 'trimmed')

    def test_gzipped_fastq_and_unclassified_folder_ignored(self):
        import gzip
        folder = self.root / 'run'
        write_fastq(folder / 'unclassified/a.fastq', reads(300, barcode=False))
        target = folder / 'barcode01/a.fastq.gz'
        target.parent.mkdir(parents=True)
        with gzip.open(target, 'wt') as handle:
            for i, sequence in enumerate(reads(300, barcode=True)):
                handle.write(f'@r{i}\n{sequence}\n+\n{"5" * len(sequence)}\n')
        self.assertEqual(self.detect(folder).status, 'untrimmed')

    def test_any_of_96_barcodes_and_flank_alone_count_as_untrimmed(self):
        from telotale.analysis.inputs.trimming import NATIVE_BARCODES, NATIVE_LEFT_FLANK
        self.assertEqual(len(NATIVE_BARCODES), 96)
        self.assertEqual(len(set(NATIVE_BARCODES)), 96)
        self.assertEqual(NATIVE_BARCODES[0], BARCODE01)
        self.assertEqual(NATIVE_BARCODES[36], 'GCTTGCGATTGATGCTTAGTATCA')   # NB37
        nb75 = [read.replace(BARCODE01, NATIVE_BARCODES[74]) for read in reads(300, barcode=True)]
        write_fastq(self.root / 'nb75/a.fastq', nb75)
        self.assertEqual(self.detect(self.root / 'nb75').status, 'untrimmed')
        # An unknown barcode still sits behind the constant flank.
        unknown = [NATIVE_LEFT_FLANK + 'ACGTTGCAACGTTGCAACGTTGCA' + read for read in reads(300, barcode=False)]
        write_fastq(self.root / 'flank/a.fastq', unknown)
        self.assertEqual(self.detect(self.root / 'flank').status, 'untrimmed')

    def test_truncated_or_corrupt_gzip_does_not_stop_detection(self):
        import gzip
        folder = self.root / 'writing' / 'barcode01'
        folder.mkdir(parents=True)
        complete = gzip.compress(''.join(f'@r{i}\n{s}\n+\n{"5" * len(s)}\n'
                                         for i, s in enumerate(reads(300, barcode=True))).encode())
        (folder / 'a_done.fastq.gz').write_bytes(complete)
        (folder / 'b_writing.fastq.gz').write_bytes(complete[: len(complete) // 2])   # EOFError
        (folder / 'c_corrupt.fastq.gz').write_bytes(complete[:20] + b'\xff' * 400)   # zlib.error
        (folder / '._a_done.fastq.gz').write_bytes(b'\x00\x05\x16\x07')            # AppleDouble
        self.assertEqual(self.detect(folder.parent).status, 'untrimmed')
        only_bad = self.root / 'bad'
        only_bad.mkdir()
        (only_bad / 'x.fastq.gz').write_bytes(complete[: len(complete) // 50])
        self.assertIsNone(self.detect(only_bad).status)   # unclear: the caller asks

    def test_mixed_or_too_few_reads_stay_undecided(self):
        write_fastq(self.root / 'mixed/a.fastq', interleave(reads(150, barcode=True), reads(150, barcode=False, seed=2)))
        write_fastq(self.root / 'few/a.fastq', reads(10, barcode=True))
        mixed, few = self.detect(self.root / 'mixed'), self.detect(self.root / 'few')
        self.assertIsNone(mixed.status)
        self.assertIn('unclear', mixed.message)
        self.assertIsNone(few.status)
        self.assertEqual(few.basis, 'none')

    def test_non_telomeric_reads_decide_when_telomeric_reads_are_scarce(self):
        write_fastq(self.root / 'plain/a.fastq', reads(300, barcode=True, telomeric=False))
        result = self.detect(self.root / 'plain')
        self.assertEqual((result.status, result.basis), ('untrimmed', 'all reads'))

    def test_bam_reads_restore_original_orientation(self):
        import shutil
        if not shutil.which('samtools'):
            self.skipTest('samtools not available')
        from telotale.analysis.inputs.trimming import _reverse_complement
        sam = self.root / 'reads.sam'
        lines = ['@HD\tVN:1.6\tSO:unsorted']
        for i, sequence in enumerate(reads(300, barcode=True)):
            if i % 2:   # mapped to the reverse strand: stored reverse-complemented
                lines.append(f'r{i}\t16\tchr1\t1\t60\t{len(sequence)}M\t*\t0\t0\t{_reverse_complement(sequence)}\t*')
            else:
                lines.append(f'r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{sequence}\t*')
        lines[0] += '\n@SQ\tSN:chr1\tLN:5000'
        sam.write_text('\n'.join(lines) + '\n')
        bam = self.root / 'barcode01' / 'reads.bam'
        bam.parent.mkdir()
        subprocess.run(['samtools', 'view', '-b', '-o', str(bam), str(sam)], check=True)
        result = self.detect(bam.parent)
        self.assertEqual(result.status, 'untrimmed')
        self.assertEqual(result.fraction, 1.0)


class RefilteringMethylationChecks(unittest.TestCase):
    """Refiltering reruns methylation exactly when the original run had it and it can run."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.fasta = Path(self.temp.name) / 'ref.fasta'
        self.fasta.write_text('>chr1_Head\nACGT\n')
        self.messages = []

    def decide(self, settings, mapping=True, references=None, modkit=True):
        from telotale.application.refilter import _refilter_methylation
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
        return _refilter_methylation(source, context, mapping, self.messages.append), config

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

    def test_external_bam_without_verified_fasta_keeps_reference_free_methylation(self):
        settings={'run_methylation_analysis':True,
                  'mapping_analysis':{'reference_verified':False,'reference_path':None}}
        run,_=self.decide(settings,references={})
        self.assertTrue(run)
        self.assertIn('recalculated',self.messages[-1])
        self.assertFalse(self.decide(settings,references={},modkit=False)[0])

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
