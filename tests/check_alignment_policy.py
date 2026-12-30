"""Centralized alignment decisions, source BAM reuse and reference provenance."""
import hashlib
import csv
import json
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch
from telotale.analysis.inputs.subtelomeric_inputs import prepare_subtelomeric_inputs
from telotale.analysis.post_analysis.rtable import read_csv
from telotale.storage.csv_fields import ensure_large_csv_fields
from telotale.contracts.alignment import BamMetadata, AlignmentAction
from telotale.workflow.alignment_policy import plan_alignment
from telotale.workflow.stages.aligner import AlignmentProcessor
from telotale.infrastructure.external_tools.commands import CommandExecutor
from telotale.infrastructure.external_tools.shell import format_command
from telotale.infrastructure.external_tools.bam_metadata import inspect_alignment_bam
from telotale.infrastructure.external_tools.reference_identity import fasta_dictionary
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.application.execution import run, run_outcome
from telotale.application.models import RunMode, RunRequest, RunOperation
from telotale.application.run_options import RunInputs, RunOutput, StageSelection, InputState, FilteringOptions, DetectionOptions
from telotale.application.cli_requests import from_arguments
from telotale.application.orchestrator import WorkflowOperator
from telotale.infrastructure.configuration.config import ConfigManager
from telotale.infrastructure.configuration.snapshots import PIPELINE_CONFIG_NAME
from telotale.storage.discovery import source_files


class AlignmentPolicyChecks(unittest.TestCase):
    def setUp(self):
        self.reference = {'chr1p': (1000, 'a'*32)}
        self.header = ('@SQ\tSN:chr1p\tLN:1000\tM5:'+'a'*32,)

    def bam(self, mapped=1, unmapped=0, **changes):
        return BamMetadata(Path('barcode01.bam'), 'barcode01', mapped, unmapped,
                           changes.pop('sort_order', 'coordinate'), changes.pop('header', self.header), **changes)

    def plan(self, *bams, **options):
        return plan_alignment(input_type='bam', bams=bams, reference=self.reference, **options)

    def test_mapped_bam_reused_with_mapping_on_or_off(self):
        for requested in (False, True):
            plan = self.plan(self.bam(), mapping_requested=requested, subtelomeric_queries=True)
            self.assertTrue(plan.mapping_enabled)
            self.assertFalse(plan.subtelomeric)
            self.assertEqual(plan.bams[0].action, AlignmentAction.REUSE)

    def test_unmapped_skips_or_aligns_only_with_explicit_permission(self):
        self.assertFalse(self.plan(self.bam(0, 4)).mapping_enabled)
        plan = self.plan(self.bam(0, 4), mapping_requested=True, subtelomeric_queries=True)
        self.assertEqual(plan.bams[0].action, AlignmentAction.ALIGN)
        self.assertTrue(plan.subtelomeric)

    def test_unmapped_methylation_without_permission_is_actionable_failure(self):
        with self.assertRaisesRegex(ValueError, 'Select Run mapping'):
            self.plan(self.bam(0, 4), methylation_required=True)

    def test_mapped_methylation_reuses_without_mapping_permission(self):
        self.assertEqual(self.plan(self.bam(), methylation_required=True).bams[0].action, AlignmentAction.REUSE)

    def test_partial_alignment_is_retained_without_remapping_unmapped_reads(self):
        bam = self.bam(3, 7)
        plan = self.plan(bam, mapping_requested=True)
        self.assertEqual(bam.mapping_status, 'partial')
        self.assertEqual(plan.bams[0].action, AlignmentAction.REUSE)
        self.assertEqual((plan.bams[0].metadata.mapped, plan.bams[0].metadata.unmapped), (3, 7))

    def test_mixed_mapped_unmapped_files_are_explicitly_unsupported(self):
        with self.assertRaisesRegex(ValueError, 'separate mapped and unmapped'):
            self.plan(self.bam(), self.bam(0, 2), mapping_requested=True)

    def test_external_reference_mismatch_or_missing_digest_reuses_source_coordinates(self):
        for header in ((), ('@SQ\tSN:chr1p\tLN:1000',), ('@SQ\tSN:mouse\tLN:1000\tM5:'+'a'*32,),
                       ('@SQ\tSN:chr1p\tLN:999\tM5:'+'a'*32,), ('@SQ\tSN:chr1p\tLN:1000\tM5:'+'b'*32,)):
            for methylation in (False, True):
                with self.subTest(header=header, methylation=methylation):
                    plan = self.plan(self.bam(header=header), mapping_requested=True,
                                     methylation_required=methylation)
                    self.assertEqual(plan.bams[0].action, AlignmentAction.REUSE)
                    self.assertFalse(plan.reference_verified)
                    self.assertFalse(plan.subtelomeric)

    def test_same_run_provenance_only_enriches_matching_reference(self):
        bare = ('@SQ\tSN:chr1p\tLN:1000',)
        self.assertTrue(self.plan(self.bam(header=bare), trusted_reference=True).reference_verified)
        plan = self.plan(self.bam(header=('@SQ\tSN:other\tLN:1000',)), trusted_reference=True)
        self.assertEqual(plan.bams[0].action, AlignmentAction.REUSE)
        self.assertFalse(plan.reference_verified)

    def test_mapped_bam_without_selected_reference_is_reused(self):
        plan = plan_alignment(input_type='bam', bams=(self.bam(),))
        self.assertEqual(plan.bams[0].action, AlignmentAction.REUSE)
        self.assertFalse(plan.reference_verified)

    def test_header_alone_cannot_prove_mapped_records(self):
        self.assertFalse(self.plan(self.bam(0, 4)).mapping_enabled)
        with self.assertRaisesRegex(ValueError, 'metadata'):
            self.plan(self.bam(None, None))
        with self.assertRaisesRegex(ValueError, 'empty'):
            self.plan(self.bam(0, 0))

    def test_coordinate_sorting_is_additional_processing_not_alignment(self):
        decision = self.plan(self.bam(sort_order='queryname')).bams[0]
        self.assertEqual(decision.action, AlignmentAction.REUSE)
        self.assertTrue(decision.needs_sort)

    def test_saved_and_reports_modes_never_authorize_alignment(self):
        saved = plan_alignment(input_type='bam', mode='refilter', bams=(self.bam(None, None),))
        self.assertEqual(saved.bams[0].action, AlignmentAction.REUSE)
        reports = plan_alignment(input_type='bam', mode='reports', mapping_requested=True, methylation_required=True)
        self.assertFalse(reports.mapping_enabled)
        self.assertEqual(reports.bams, ())

    def test_fastq_preserves_explicit_and_established_workflow_requests(self):
        for mapping, methylation, enabled in ((False, False, False), (True, False, True), (False, True, True)):
            plan = plan_alignment(input_type='fastq', mapping_requested=mapping, methylation_required=methylation,
                                  subtelomeric_queries=not methylation)
            self.assertEqual(plan.mapping_enabled, enabled)


class BamIndexPublicationChecks(unittest.TestCase):
    """Index failures must leave a linked source index intact and clean staging."""
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='telotale-index with spaces-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.bam = self.root/'managed reads.bam'
        self.bam.write_bytes(b'unchanged BAM fixture')
        self.source_index = self.root/'original.bam.bai'
        self.source_index.write_bytes(b'original source index')
        self.index = Path(str(self.bam)+'.bai')
        os.link(self.source_index, self.index)
        self.temporary_index = self.index.with_name(self.index.name+'.tmp.bai')
        self.executor = Mock()
        self.processor = AlignmentProcessor(SimpleNamespace(command_executor=self.executor,
            path_manager=SimpleNamespace(get_aligned_dir_path=lambda: self.root)))

    def write_temporary_index(self, command, **options):
        # Positional output is supported by both samtools 1.13 and newer versions.
        self.assertEqual(command, format_command(['samtools', 'index', self.bam, self.temporary_index]))
        self.assertEqual(self.index.read_bytes(), b'original source index')
        self.assertTrue(self.index.samefile(self.source_index))
        self.temporary_index.write_bytes(b'completed new index')

    def assert_originals_preserved(self):
        self.assertEqual(self.bam.read_bytes(), b'unchanged BAM fixture')
        self.assertEqual(self.source_index.read_bytes(), b'original source index')
        self.assertFalse(self.temporary_index.exists())

    def test_positional_index_output_is_published_without_writing_through_source_link(self):
        self.executor.execute.side_effect = self.write_temporary_index
        self.processor._index_bam(self.bam)
        self.assertEqual(self.index.read_bytes(), b'completed new index')
        self.assertFalse(self.index.samefile(self.source_index))
        self.assert_originals_preserved()

    def test_failed_indexing_removes_partial_output_and_preserves_existing_link(self):
        def fail(command, **options):
            self.write_temporary_index(command, **options)
            raise subprocess.CalledProcessError(1, command)
        self.executor.execute.side_effect = fail
        with self.assertRaises(subprocess.CalledProcessError):
            self.processor._index_bam(self.bam)
        self.assertEqual(self.index.read_bytes(), b'original source index')
        self.assertTrue(self.index.samefile(self.source_index))
        self.assert_originals_preserved()

    def test_cancelled_indexing_cleans_temporary_output_without_publishing(self):
        def cancel(command, **options):
            self.write_temporary_index(command, **options)
            raise WorkflowCancelled()
        self.executor.execute.side_effect = cancel
        with self.assertRaises(WorkflowCancelled):
            self.processor._index_bam(self.bam)
        self.assertEqual(self.index.read_bytes(), b'original source index')
        self.assertTrue(self.index.samefile(self.source_index))
        self.assert_originals_preserved()

    def test_live_index_command_cancellation_cleans_output_and_reaps_process(self):
        import sys
        marker = self.root/'indexing-started'
        executor = CommandExecutor(Mock())
        executor.stop_callback = marker.exists
        self.processor.context.command_executor = executor
        children = []
        spawn = executor.popen
        def track_process(*args, **options):
            process = spawn(*args, **options)
            children.append(process)
            return process
        # A controlled slow index writer makes cancellation deterministic without
        # depending on the speed or size of an actual samtools index operation.
        program = ('from pathlib import Path;import sys,time;'
                   'Path(sys.argv[1]).write_bytes(b"partial index");'
                   'Path(sys.argv[2]).write_text("started");time.sleep(60)')
        command = format_command([sys.executable, '-u', '-c', program,
                                  self.temporary_index, marker])
        with patch.object(executor, 'popen', side_effect=track_process), \
             patch('telotale.workflow.stages.aligner.format_command', return_value=command):
            with self.assertRaises(WorkflowCancelled):
                self.processor._index_bam(self.bam)
        self.assertTrue(marker.exists())
        self.assertTrue(children)
        self.assertTrue(all(process.poll() is not None for process in children))
        self.assertEqual(self.index.read_bytes(), b'original source index')
        self.assertTrue(self.index.samefile(self.source_index))
        self.assert_originals_preserved()

    def test_publication_failure_keeps_existing_index_and_cleans_temporary_output(self):
        self.executor.execute.side_effect = self.write_temporary_index
        with patch.object(Path, 'replace', side_effect=PermissionError('index is locked')):
            with self.assertRaisesRegex(PermissionError, 'index is locked'):
                self.processor._index_bam(self.bam)
        self.assertEqual(self.index.read_bytes(), b'original source index')
        self.assertTrue(self.index.samefile(self.source_index))
        self.assert_originals_preserved()


class SubtelomericCsvChecks(unittest.TestCase):
    """Long read annotations must not block mapping or subsequent filtering."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory(prefix='telotale-long-field-')
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        previous = csv.field_size_limit()
        self.addCleanup(csv.field_size_limit, previous)
        csv.field_size_limit(131072)
        self.summary = self.root/'barcode01_summary.csv'
        self.fasta = self.root/'subtelomeric.fasta'
        self.annotation = json.dumps({'matches': [[i, i+5, 'CCCTAA'] for i in range(1, 60001, 6)]})
        self.assertGreater(len(self.annotation), 131072)
        self.columns = ['Serial', 'sequence_ID', 'sequence_length', 'Telomere_start', 'Telomere_end', 'repeat_summary']
        with self.summary.open('w', encoding='utf-8', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(self.columns)
            writer.writerow([1, 'long_read', 200000, 1, 60, self.annotation])
            writer.writerow([2, 'short_read', 100, 1, 60, '{}'])
        self.fasta.write_text(';nanotel_subtelomeric_v1 rc=0 right_edge=0 method=exact\n'
            '>subtelo_1 start=60 end=200000 length=200000\n'+'G'*199940+'\n'
            '>subtelo_2 start=60 end=100 length=100\n'+'G'*40+'\n', encoding='utf-8')

    def test_large_annotation_preserves_mapping_ids_and_coordinates(self):
        prepared = prepare_subtelomeric_inputs(self.summary, self.fasta, boundary_method='exact')
        self.assertEqual(prepared.source_rows, 2)
        self.assertEqual(prepared.queries, 2)
        self.assertEqual([row['read_id'] for row in prepared.coordinates.values()], ['long_read', 'short_read'])
        self.assertEqual((prepared.coordinates['subtelo_1']['original_start'],
                          prepared.coordinates['subtelo_1']['original_end']), (60, 200000))
        self.assertEqual((prepared.coordinates['subtelo_2']['original_start'],
                          prepared.coordinates['subtelo_2']['original_end']), (60, 100))

    def test_filtering_table_reader_preserves_complete_large_field_independently(self):
        columns, rows = read_csv(self.summary, all_character=True)
        self.assertEqual(columns, self.columns)
        self.assertEqual([row['sequence_ID'] for row in rows], ['long_read', 'short_read'])
        self.assertEqual(rows[0]['repeat_summary'], self.annotation)
        self.assertEqual(json.loads(rows[0]['repeat_summary'])['matches'][-1], [59995, 60000, 'CCCTAA'])

    def test_large_fields_do_not_bypass_boundary_validation_or_cancellation(self):
        self.fasta.write_text(self.fasta.read_text().replace('start=60 end=200000', 'start=61 end=200000'))
        with self.assertRaisesRegex(ValueError, 'disagrees'):
            prepare_subtelomeric_inputs(self.summary, self.fasta, boundary_method='exact')
        with self.assertRaises(WorkflowCancelled):
            prepare_subtelomeric_inputs(self.summary, self.fasta, boundary_method='exact',
                check_cancelled=Mock(side_effect=WorkflowCancelled()))

    def test_existing_larger_csv_capacity_is_not_lowered(self):
        with patch('telotale.storage.csv_fields.csv.field_size_limit', return_value=1 << 31) as limit:
            ensure_large_csv_fields()
        limit.assert_called_once_with()

    def test_alignment_log_omits_redundant_input_type_detection(self):
        reads = self.root/'reads.fastq'
        reads.write_text('@read\nACGT\n+\nIIII\n')
        logger = Mock()
        context = SimpleNamespace(logger=logger, validate_tools=lambda names: True,
            path_manager=SimpleNamespace(get_aligned_dir_path=lambda: self.root/'aligned'))
        processor = AlignmentProcessor(context)
        plan = SimpleNamespace(mapping_enabled=True, subtelomeric=False, input_type='fastq')
        with patch.object(processor, '_run_minimap2_alignment', return_value=[]), \
             patch.object(processor, '_write_alignment_summary'), \
             patch.object(processor, '_collect_statistics', return_value={}):
            result = processor.execute(str(reads), alignment_plan=plan)
        self.assertTrue(result.success, result.error)
        messages = [str(call.args[0]) for call in logger.info.call_args_list]
        self.assertFalse(any('detected input type' in message.lower() for message in messages))


@unittest.skipUnless(shutil.which('samtools'), 'samtools required for controlled real BAM fixtures')
class RealAlignmentPolicyChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='telotale-policy-')
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.reference = self.root/'selected reference.fasta'
        randomizer = random.Random(107)
        self.bases = ''.join(randomizer.choices('ACGT', k=5000))
        self.reference.write_text('>chr1_Head\n'+self.bases+'\n')
        self.input = self.root/'input/barcode01'
        self.input.mkdir(parents=True)
        self.logger = Mock()
        self.executor = CommandExecutor(self.logger)
        self.context = SimpleNamespace(logger=self.logger, command_executor=self.executor,
            config_manager=SimpleNamespace(get_reference_path=lambda organism: self.reference,
                                           get_alignment_params=lambda: {}),
            path_manager=SimpleNamespace(get_aligned_dir_path=lambda: self.root/'aligned'),
            validate_tools=lambda names: all(self.executor.check_tool_available(name) for name in names))
        self.processor = AlignmentProcessor(self.context)

    def bam(self, *, mapped=1, unmapped=0, digest=True, wrong=False, order='coordinate', secondary=0):
        name = 'wrong' if wrong else 'chr1_Head'
        sam = self.root/'source.sam'
        header = f'@HD\tVN:1.6\tSO:{order}\n@SQ\tSN:{name}\tLN:5000'
        if digest:
            header += '\tM5:'+hashlib.md5(self.bases.encode()).hexdigest()
        rows = [header]
        for index in range(mapped):
            rows.append(f'mapped{index}\t0\t{name}\t101\t60\t200M\t*\t0\t0\t{self.bases[100:300]}\t'+ 'I'*200)
        for index in range(secondary):
            rows.append(f'secondary{index}\t256\t{name}\t101\t60\t200M\t*\t0\t0\t{self.bases[100:300]}\t'+ 'I'*200)
        for index in range(unmapped):
            rows.append(f'unmapped{index}\t4\t*\t0\t0\t*\t*\t0\t0\t'+ 'C'*200+'\t'+'I'*200)
        sam.write_text('\n'.join(rows)+'\n')
        path = self.input/'source.bam'
        subprocess.run(['samtools', 'view', '-b', '-o', str(path), str(sam)], check=True, capture_output=True)
        return path

    def test_mapped_bam_reuse_never_invokes_any_aligner_and_keeps_source_unchanged(self):
        for requested in (False, True):
            with self.subTest(mapping=requested):
                source = self.bam()
                before = source.read_bytes()
                plan = self.processor.plan_input(self.input.parent, 'human', mapping_requested=requested)
                with patch.object(self.processor, '_align_one_file', side_effect=AssertionError('No alignment')), \
                     patch.object(self.processor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut alignment')):
                    result = self.processor.execute(str(self.input.parent), 'human', alignment_plan=plan)
                self.assertTrue(result.success, result.error)
                output = self.root/'aligned/aligned_barcode01_1.bam'
                self.assertEqual(output.read_bytes(), before)
                self.assertEqual(source.read_bytes(), before)
                self.assertTrue(Path(str(output)+'.bai').is_file())
                self.assertFalse(Path(str(source)+'.bai').exists())
                owned_output = (self.root/'aligned').resolve()
                self.assertTrue(owned_output.is_relative_to(self.root.resolve()))
                shutil.rmtree(owned_output)

    def test_new_and_replaced_indexes_are_usable_for_region_queries(self):
        source = self.bam(mapped=1, unmapped=1)
        original = source.read_bytes()
        for attempt in range(2):
            with self.subTest(existing_index=bool(attempt)):
                self.processor._index_bam(source)
                count = subprocess.check_output(
                    ['samtools', 'view', '-c', str(source), 'chr1_Head:101-200'], text=True)
                self.assertEqual(count.strip(), '1')
                self.assertEqual(source.read_bytes(), original)
                self.assertFalse(Path(str(source)+'.bai.tmp.bai').exists())

    def test_repeated_reuse_preserves_original_bam_and_linked_source_index(self):
        import os
        source = self.bam()
        subprocess.run(['samtools', 'index', str(source)], check=True, capture_output=True)
        source_index = Path(str(source)+'.bai')
        original_index = source_index.read_bytes()
        original_bam = source.read_bytes()
        self.assertTrue(self.processor.execute(str(self.input.parent), 'human').success)
        output_index = self.root/'aligned/aligned_barcode01_1.bam.bai'
        output_index.unlink()
        os.link(source_index, output_index)
        result = self.processor.execute(str(self.input.parent), 'human')
        self.assertTrue(result.success, result.error)
        self.assertEqual(source.read_bytes(), original_bam)
        self.assertEqual(source_index.read_bytes(), original_index)
        self.assertFalse(output_index.samefile(source_index))

    def test_partial_bam_counts_ignore_secondary_records_and_reuse_every_record(self):
        source = self.bam(mapped=1, unmapped=1, secondary=2)
        metadata = inspect_alignment_bam(source, 'barcode01', self.executor)
        self.assertEqual((metadata.mapped, metadata.unmapped, metadata.mapping_status), (1, 1, 'partial'))
        before = source.read_bytes()
        with patch.object(self.processor, '_align_one_file', side_effect=AssertionError('No remapping')):
            result = self.processor.execute(str(self.input.parent), 'human')
        self.assertTrue(result.success, result.error)
        self.assertEqual((self.root/'aligned/aligned_barcode01_1.bam').read_bytes(), before)

    def test_secondary_mapping_alone_cannot_trigger_complete_remapping(self):
        self.bam(mapped=0, unmapped=2, secondary=1)
        plan = self.processor.plan_input(self.input.parent, 'human', mapping_requested=True)
        self.assertEqual(plan.bams[0].metadata.mapped, 0)
        self.assertEqual(plan.bams[0].metadata.mapped_records, 1)
        self.assertEqual(plan.bams[0].action, AlignmentAction.REUSE)
        with patch.object(self.processor, '_align_one_file', side_effect=AssertionError('No remapping')):
            result = self.processor.execute(str(self.input.parent), 'human', alignment_plan=plan)
        self.assertTrue(result.success, result.error)

    def test_external_mapped_bam_reuses_without_selected_reference_or_digest(self):
        for options in (dict(wrong=True), dict(digest=False), dict()):
            with self.subTest(options=options):
                source = self.bam(**options)
                before = source.read_bytes()
                with patch.object(self.context.config_manager, 'get_reference_path', return_value=self.root/'absent.fa'), \
                     patch.object(self.processor, '_align_one_file', side_effect=AssertionError('No remapping')):
                    plan = self.processor.plan_input(self.input.parent, 'human')
                    self.assertFalse(plan.reference_verified)
                    result = self.processor.execute(str(self.input.parent), 'human', alignment_plan=plan)
                self.assertTrue(result.success, result.error)
                output = self.root/'aligned/aligned_barcode01_1.bam'
                self.assertEqual(output.read_bytes(), before)
                self.assertEqual(source.read_bytes(), before)
                output.unlink()
                Path(str(output)+'.bai').unlink()

    def test_corrupt_bam_does_not_turn_failed_inspection_into_unmapped(self):
        path = self.input/'source.bam'
        path.write_bytes(b'not a BAM')
        with patch.object(self.processor, '_align_one_file') as align:
            result = self.processor.execute(str(self.input.parent), 'human')
        self.assertFalse(result.success)
        align.assert_not_called()

    def test_unmapped_header_dictionary_does_not_enable_reuse(self):
        self.bam(mapped=0, unmapped=2)
        plan = self.processor.plan_input(self.input.parent, 'human', mapping_requested=False)
        self.assertFalse(plan.mapping_enabled)
        with self.assertRaisesRegex(ValueError, 'mapping is required'):
            self.processor.plan_input(self.input.parent, 'human', methylation_required=True)

    def test_coordinate_sort_derivative_is_logged_without_realigning(self):
        source = self.bam(order='queryname')
        before = source.read_bytes()
        with patch.object(self.processor, '_align_one_file', side_effect=AssertionError('No alignment')):
            result = self.processor.execute(str(self.input.parent), 'human')
        self.assertTrue(result.success, result.error)
        self.assertEqual(source.read_bytes(), before)
        header = subprocess.check_output(['samtools', 'view', '-H', str(self.root/'aligned/aligned_barcode01_1.bam')], text=True)
        self.assertIn('SO:coordinate', header)

    def test_requested_reference_is_checked_before_detection_but_unmapped_skip_needs_none(self):
        self.bam(mapped=0, unmapped=2)
        self.reference.unlink()
        self.assertFalse(self.processor.plan_input(self.input.parent, 'human', mapping_requested=False).mapping_enabled)
        with self.assertRaisesRegex(ValueError, 'reference FASTA not found'):
            self.processor.plan_input(self.input.parent, 'human', mapping_requested=True)

    def test_changed_bam_after_planning_is_rejected(self):
        source = self.bam()
        plan = self.processor.plan_input(self.input.parent, 'human')
        source.write_bytes(source.read_bytes()+b'changed')
        result = self.processor.execute(str(self.input.parent), 'human', alignment_plan=plan)
        self.assertFalse(result.success)
        self.assertIn('changed after alignment planning', result.error)

    def test_readonly_reuse_does_not_require_minimap2(self):
        self.bam()
        self.context.validate_tools = lambda names: names == ['samtools']
        result = self.processor.execute(str(self.input.parent), 'human')
        self.assertTrue(result.success, result.error)

    def test_cli_and_gui_style_inputs_make_the_same_authoritative_decision(self):
        source = self.bam()
        config = ConfigManager().config
        config['paths']['references']['human'] = str(self.reference)
        settings = self.root/'config.json'
        settings.write_text(json.dumps(config))
        cli = from_arguments(SimpleNamespace(input=str(self.input.parent), config=str(settings),
            organism='human', trim_status='trimmed', mapping=False, output_dir=str(self.root), trial_name='cli'), RunOperation.READS)
        gui = RunRequest(operation=RunOperation.READS, inputs=RunInputs(str(self.input.parent), 'bam'),
            stages=StageSelection(mapping=False), state=InputState('trimmed', True, False))
        decisions = [self.processor.plan_input(request.inputs.path, 'human', mapping_requested=request.stages.mapping)
                     for request in (cli, gui)]
        self.assertEqual(decisions[0], decisions[1])
        self.assertEqual(decisions[0].bams[0].action, AlignmentAction.REUSE)

    def telomeric_bam(self, *, modifications=False, mapped=True):
        sequence = 'CCCTAA'*60 + self.bases[100:3100]
        digest = hashlib.md5(self.bases.encode()).hexdigest()
        header = f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1_Head\tLN:5000\tM5:{digest}\n'
        alignment = '0\tchr1_Head\t101\t60\t360S3000M' if mapped else '4\t*\t0\t0\t*'
        row = f'telomeric-read\t{alignment}\t*\t0\t0\t{sequence}\t'+'I'*len(sequence)
        if modifications:
            count = sequence.count('C')
            row += '\tMM:Z:C+m,'+','.join(['0']*count)+';\tML:B:C,'+','.join(['255']*count)+'\tMN:i:'+str(len(sequence))
        sam = self.root/'telomeric.sam'
        sam.write_text(header+row+'\n')
        bam = self.input/'source.bam'
        subprocess.run(['samtools', 'view', '-b', '-o', str(bam), str(sam)], check=True, capture_output=True)
        return bam

    def workflow_request(self, *, mapping=False, methylation=False):
        config = ConfigManager().config
        config['paths']['references']['human'] = str(self.reference)
        config['nanotel'].update(include_km=False, workers=1)
        return RunRequest(operation=RunOperation.READS, inputs=RunInputs(str(self.input.parent), 'bam'),
            output=RunOutput(str(self.root/'runs')), organism='human', configuration=config,
            stages=StageSelection(mapping=mapping, methylation=methylation), state=InputState('trimmed', False, methylation),
            filtering=FilteringOptions(min_read_length=100), detection=DetectionOptions(allow_mismatch=True))

    def test_unmapped_new_analysis_ignores_a_wrong_gui_hint_and_does_not_align(self):
        from dataclasses import replace
        source = self.telomeric_bam(mapped=False)
        before = source.read_bytes()
        request = replace(self.workflow_request(mapping=False), state=InputState('trimmed', True, False))
        with patch.object(AlignmentProcessor, '_align_one_file', side_effect=AssertionError('No alignment')), \
             patch.object(AlignmentProcessor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut alignment')):
            result = run_outcome(request)
        self.assertTrue(result.success, result)
        self.assertTrue(result.reports_succeeded)
        self.assertEqual(source.read_bytes(), before)
        self.assertFalse(list((result.output_paths['results_dir'].parent/'processing/aligned').glob('*.bam')))

    def test_legacy_direct_bam_alignment_cannot_bypass_policy(self):
        source = self.bam()
        with patch.object(self.processor, '_align_one_file') as align:
            with self.assertRaisesRegex(ValueError, 'authoritative per-file plan'):
                self.processor._run_minimap2_alignment(self.input, 'human', 'bam')
        align.assert_not_called()

    def test_link_only_request_cannot_trigger_alignment_or_sorting(self):
        self.bam(mapped=0, unmapped=2)
        with patch.object(self.processor, '_align_one_file') as align:
            result = self.processor.execute(str(self.input.parent), 'human', link_inputs_only=True)
        self.assertFalse(result.success)
        self.assertIn('Link-only', result.error)
        align.assert_not_called()

    def test_real_cli_adapter_reuses_mapped_bam_with_mapping_disabled(self):
        from telotale.cli import _run_command
        source = self.telomeric_bam()
        request = self.workflow_request()
        config_path = self.root/'cli-config.json'
        config = request.config_data
        config['nanotel']['min_read_length'] = 100
        config_path.write_text(json.dumps(config))
        args = SimpleNamespace(input=str(self.input.parent), config=str(config_path), output_dir=str(self.root/'cli'),
                               trial_name='reuse', organism='human', trim_status='trimmed', mapping=False)
        with patch.object(AlignmentProcessor, '_align_one_file', side_effect=AssertionError('No minimap2')), \
             patch.object(AlignmentProcessor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut alignment')):
            code = _run_command(args, operation=RunOperation.READS)
        self.assertEqual(code, 0)
        self.assertTrue((self.root/'cli/reuse/processing/aligned/aligned_barcode01_1.bam').is_file())

    def test_custom_reference_and_missing_m5_complete_with_original_mapping(self):
        source = self.telomeric_bam()
        sam = subprocess.check_output(['samtools','view','-h',str(source)],text=True)
        sam = re.sub(r'\tM5:[^\t\n]+', '', sam)
        original = self.root/'custom.sam'
        original.write_text(sam)
        subprocess.run(['samtools','view','-b','-o',str(source),str(original)],check=True,capture_output=True)
        before = source.read_bytes()
        request = self.workflow_request()
        # Keep the BAM's reference and supply an unrelated current FASTA.
        self.reference.write_text('>different_reference\n'+'A'*200+'\n')
        with patch.object(AlignmentProcessor, '_align_one_file', side_effect=AssertionError('No remapping')), \
             patch.object(AlignmentProcessor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut alignment')):
            result = run_outcome(request)
        self.assertTrue(result.success, result)
        self.assertTrue(result.reports_succeeded)
        self.assertEqual(source.read_bytes(), before)
        config = json.loads((result.output_paths['results_dir']/'reports'/PIPELINE_CONFIG_NAME).read_text())
        self.assertFalse(config['mapping_analysis']['reference_verified'])
        self.assertIsNone(config['mapping_analysis']['reference_path'])
        bam = result.output_paths['results_dir'].parent/'processing/aligned/aligned_barcode01_1.bam'
        self.assertEqual(bam.read_bytes(),before)
        self.assertIn('chr1_Head',subprocess.check_output(['samtools','view',str(bam)],text=True))
        with patch.object(AlignmentProcessor, '_align_one_file', side_effect=AssertionError('No remapping')), \
             patch.object(AlignmentProcessor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut alignment')):
            updated=run_outcome(RunRequest(mode=RunMode.REFILTER,
                inputs=RunInputs(str(result.output_paths['results_dir']),'project'),
                output=RunOutput(str(self.root/'external-refilter')),configuration=request.config_data,
                state=InputState('trimmed'),filtering=FilteringOptions(min_read_length=100)))
        self.assertTrue(updated.success,updated)
        self.assertTrue(updated.reports_succeeded)
        saved=json.loads((updated.output_paths['results_dir']/'reports'/PIPELINE_CONFIG_NAME).read_text())
        self.assertFalse(saved['mapping_analysis']['reference_verified'])
        self.assertIsNone(saved['mapping_analysis']['reference_path'])
        self.assertEqual(source.read_bytes(),before)
        for results in (result.output_paths['results_dir'],updated.output_paths['results_dir']):
            rows=next(source_files(results/'nanotel','filtered_summary*.csv')).read_text(encoding='utf-8-sig')
            self.assertIn('telomeric-read',rows)


    def test_new_and_refilter_reuse_actual_bam_without_any_aligner(self):
        source = self.telomeric_bam()
        before = source.read_bytes()
        with patch.object(AlignmentProcessor, '_align_one_file', side_effect=AssertionError('No minimap2')), \
             patch.object(AlignmentProcessor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut-query alignment')):
            outcome = run_outcome(self.workflow_request(mapping=False))
            self.assertTrue(outcome.success, outcome)
            self.assertTrue(outcome.reports_succeeded)
            results = outcome.output_paths['results_dir']
            self.assertTrue((results.parent/'processing/aligned/aligned_barcode01_1.bam').is_file())
            updated = run_outcome(RunRequest(mode=RunMode.REFILTER, inputs=RunInputs(str(results), 'project'),
                output=RunOutput(str(self.root/'refilter')), configuration=self.workflow_request().config_data,
                state=InputState('trimmed'), filtering=FilteringOptions(min_read_length=100)))
            self.assertTrue(updated.success, updated)
            self.assertTrue(updated.reports_succeeded)
        self.assertEqual(source.read_bytes(), before)
        for output in (results, updated.output_paths['results_dir']):
            table = next(source_files(output/'nanotel', 'filtered_summary*.csv')).read_text(encoding='utf-8-sig')
            self.assertIn('telomeric-read', table)

    @unittest.skipUnless(shutil.which('modkit'), 'modkit required for real methylation reuse')
    def test_methylation_uses_existing_alignment_with_mapping_disabled(self):
        source = self.telomeric_bam(modifications=True)
        before = source.read_bytes()
        with patch.object(AlignmentProcessor, '_align_one_file', side_effect=AssertionError('No remapping')), \
             patch.object(AlignmentProcessor, '_run_subtelomeric_alignment', side_effect=AssertionError('No cut alignment')):
            result = run_outcome(self.workflow_request(mapping=False, methylation=True))
        self.assertTrue(result.success, result)
        self.assertTrue(result.reports_succeeded)
        summaries = list(result.output_paths['results_dir'].rglob('methylation_summary_statistics.csv'))
        self.assertTrue(summaries, 'Expected actual methylation statistics from preserved MM/ML tags')
        self.assertEqual(source.read_bytes(), before)

    def test_reports_only_never_inspects_or_plans_bams(self):
        with patch('telotale.reports.publication.rebuild_reports', return_value=self.root/'report.html'), \
             patch.object(AlignmentProcessor, 'plan_input', side_effect=AssertionError('No alignment planning')):
            result = run(RunRequest(mode=RunMode.REPORTS, inputs=RunInputs('saved', 'project')))
        self.assertTrue(result.success)

    def test_planning_obeys_cancellation_before_io(self):
        self.executor.stop_callback = lambda: True
        with self.assertRaises(WorkflowCancelled):
            self.processor.plan_input('missing', 'human')


if __name__ == '__main__':
    unittest.main()
