"""Saved mapping inputs are validated before staging, without realignment."""
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

ROOT = Path(__file__).resolve().parents[1]
from telotale.workflow.stages.project_sources import ProjectSources
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class ProjectMappingSourceChecks(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.project = self.root / 'original'
        self.results = self.project / 'results'
        self.results.mkdir(parents=True)
        self.default = self.project / 'processing/aligned'
        self.target = self.root / 'refiltering/processing/aligned'
        source = self.results / 'barcode01_summary.csv'
        source.write_text('sequence_ID,length\nread-one,5000\n')
        empty = self.results / 'barcode02_summary.csv'
        empty.write_text('sequence_ID,length\n,\n')
        self.source = ProjectSources(self.project, self.results,
            {'barcode01': source, 'barcode02': empty}, None, {}, 'human')
        self.operator = SimpleNamespace(context=SimpleNamespace(
            logger=Mock(), path_manager=SimpleNamespace(get_aligned_dir_path=lambda: self.target)))

    def saved_alignment(self, folder=None, *, barcode='barcode01', mapq='alignment_mapq',
                        summary='alignment_summary.txt', filtered=False):
        folder = folder or self.default
        folder.mkdir(parents=True, exist_ok=True)
        # The preparation stage links these opaque files; it does not decode BAMs.
        prefix = 'filtered_' if filtered else ''
        bam = folder / barcode / (prefix + 'aligned_' + barcode + '.bam')
        bam.parent.mkdir(exist_ok=True)
        bam.write_bytes(b'original BAM fixture')
        Path(str(bam) + '.bai').write_bytes(b'original index fixture')
        headers = ['read_id', 'alignment_direction', 'alignment_genome',
                   'alignment_genome_start', 'alignment_genome_end', mapq]
        table = folder / summary
        table.write_text('\t'.join(headers) + '\n')
        return bam, table

    def prepare(self, check_cancelled=lambda: None):
        self.source.prepare_mapping(self.operator, check_cancelled)

    def test_stages_original_bams_indexes_and_preferred_summary(self):
        bam, summary = self.saved_alignment()
        (self.default / 'sequencing_summary.txt').write_text('invalid secondary summary')
        filtered = self.default / 'barcode01/filtered_ignored.bam'
        filtered.write_bytes(b'old filtered reads')
        self.prepare()
        self.assertEqual((self.target / bam.relative_to(self.default)).read_bytes(), bam.read_bytes())
        self.assertEqual(Path(str(self.target / bam.relative_to(self.default)) + '.bai').read_bytes(), b'original index fixture')
        self.assertEqual((self.target / summary.name).read_bytes(), summary.read_bytes())
        self.assertFalse((self.target / 'barcode01/filtered_ignored.bam').exists())
        self.assertFalse((self.target / 'sequencing_summary.txt').exists())
        self.operator.context.logger.info.assert_called_once()

    def test_default_folder_precedes_recorded_folder(self):
        self.saved_alignment()
        recorded = self.root / 'saved/aligned'
        bam, _ = self.saved_alignment(recorded)
        bam.write_bytes(b'other complete saved BAM')
        self.source.settings['mapping_analysis'] = {'bam_dir': str(recorded)}
        self.prepare()
        self.assertEqual((self.target / bam.relative_to(recorded)).read_bytes(), b'original BAM fixture')

    def test_incomplete_default_falls_back_to_recorded_aligned_folder(self):
        self.saved_alignment(barcode='barcode03')
        recorded = self.root / 'saved/aligned'
        bam, summary = self.saved_alignment(recorded, summary='sequencing_summary.txt')
        self.source.settings['mapping_analysis'] = {'bam_dir': str(recorded)}
        self.prepare()
        self.assertEqual((self.target / bam.relative_to(recorded)).read_bytes(), bam.read_bytes())
        self.assertTrue((self.target / summary.name).exists())

    def test_mapq_header_aliases_are_all_accepted(self):
        for index, mapq in enumerate(('alignment_mapq', 'mapq', 'mapping_quality', 'alignment_mapping_quality')):
            with self.subTest(mapq=mapq):
                self.target = self.root / ('target' + str(index))
                self.saved_alignment(mapq=mapq)
                self.prepare()
                self.assertTrue((self.target / 'alignment_summary.txt').exists())

    def test_invalid_sources_fail_before_staging(self):
        for index, reason in enumerate(('missing barcode', 'filtered only', 'bad headers', 'missing summary', 'no BAM')):
            with self.subTest(reason=reason):
                folder = self.root / str(index) / 'aligned'
                self.source.root = self.root / ('absent' + str(index))
                self.source.settings['mapping_analysis'] = {'bam_dir': str(folder)}
                bam, summary = self.saved_alignment(folder, barcode='barcode03' if index == 0 else 'barcode01',
                                                     filtered=index == 1)
                if index == 2:
                    summary.write_text('read_id\tmapq\n')
                elif index == 3:
                    summary.unlink()
                elif index == 4:
                    bam.unlink()
                with self.assertRaisesRegex(ValueError, 'No alignment was rerun'):
                    self.prepare()
                self.assertFalse(self.target.exists())

    def test_recorded_directory_must_be_named_aligned(self):
        recorded = self.root / 'saved/mapping'
        self.saved_alignment(recorded)
        self.source.settings['mapping_analysis'] = {'bam_dir': str(recorded)}
        with self.assertRaisesRegex(ValueError, 'original unfiltered BAMs'):
            self.prepare()
        self.assertFalse(self.target.exists())

    def test_all_destinations_are_checked_before_any_link_is_created(self):
        bam, _ = self.saved_alignment()
        collision = self.target / bam.relative_to(self.default)
        collision.parent.mkdir(parents=True)
        collision.write_bytes(b'existing destination')
        with self.assertRaisesRegex(FileExistsError, 'Mapping input destination already exists'):
            self.prepare()
        self.assertEqual(collision.read_bytes(), b'existing destination')
        self.assertFalse((self.target / 'alignment_summary.txt').exists())

    def test_cancellation_stops_staging_before_the_next_file(self):
        bam, _ = self.saved_alignment()
        def cancel_after_summary():
            if (self.target / 'alignment_summary.txt').exists():
                raise WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):
            self.prepare(cancel_after_summary)
        self.assertTrue((self.target / 'alignment_summary.txt').exists())
        self.assertFalse((self.target / bam.relative_to(self.default)).exists())
        self.operator.context.logger.info.assert_not_called()


if __name__ == '__main__':
    unittest.main()
