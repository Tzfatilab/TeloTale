"""Tagged BAM routing and reference checks without changing methylation filters."""
import gzip
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parents[1]
from telotale.application.planning import _derive_analysis_flags
from telotale.contracts.alignment import BamMetadata
from telotale.workflow.alignment_policy import plan_alignment
from telotale.application.orchestrator import WorkflowOperator
from telotale.workflow.stages.aligner import AlignmentProcessor
from telotale.application.stages import ProcessorResult
from telotale.analysis.post_analysis import mapping
from telotale.infrastructure.external_tools.reference_identity import fasta_dictionary, header_matches_reference
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class MethylationRoutingChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.reference = self.root/'selected reference.fasta'
        self.reference.write_text('>chr1_Head description\nacgt\n CCGT \n>chr1_Tail\nTTCCAACC\n')
        self.expected = fasta_dictionary(self.reference)
        self.source = self.root/'input/barcode05/source.bam'
        self.source.parent.mkdir(parents=True)
        self.source.write_bytes(b'original BAM placeholder')
        self.context = SimpleNamespace(
            logger=Mock(), command_executor=Mock(), validate_tools=Mock(return_value=True),
            config_manager=SimpleNamespace(get_reference_path=lambda organism:self.reference,
                                           get_alignment_params=lambda:{'minimap_preset':'map-ont'}),
            path_manager=SimpleNamespace(get_aligned_dir_path=lambda:self.root/'aligned'))
        self.aligner = AlignmentProcessor(self.context)
        self.aligner.output_dir.mkdir()

    def header(self, digests=True):
        return '@HD\tVN:1.6\tSO:coordinate\n' + ''.join(
            f'@SQ\tSN:{name}\tLN:{length}' + (f'\tM5:{digest}' if digests else '') + '\n'
            for name, (length,digest) in self.expected.items())

    def test_bam_methylation_does_not_silently_grant_mapping_permission(self):
        for aligned in (False, None, True):
            result = _derive_analysis_flags(bam_path='input', bam_is_aligned=aligned,
                bam_has_modifications=True, methylation_type='none', chromosome_mapping=False,
                nanotel_mapping=False, run_bam_methylation=True)
            self.assertTrue(result['has_methylation'])
            self.assertFalse(result['nanotel_mapping'])

    def test_bam_methylation_is_opt_in_even_with_tags_or_pod5_selection(self):
        for aligned in (False, None, True):
            for mode in ('none', '5mCG', '5mCG_5hmCG'):
                result = _derive_analysis_flags(bam_path='input', bam_is_aligned=aligned,
                    bam_has_modifications=True, methylation_type=mode, chromosome_mapping=False,
                    nanotel_mapping=False)
                self.assertFalse(result['has_methylation'])
                self.assertFalse(result['nanotel_mapping'])

    def test_requested_bam_methylation_requires_verified_modification_tags(self):
        for modifications in (False, None):
            with self.subTest(modifications=modifications), self.assertRaisesRegex(ValueError, 'MM/ML'):
                _derive_analysis_flags(bam_path='input', bam_is_aligned=False,
                    bam_has_modifications=modifications, methylation_type='none',
                    chromosome_mapping=False, nanotel_mapping=False, run_bam_methylation=True)

    def test_bam_choice_does_not_change_pod5_methylation_selection(self):
        for enabled in (False, True):
            for mode in ('none', '5mCG'):
                result = _derive_analysis_flags(bam_path='', bam_is_aligned=None,
                    bam_has_modifications=None, methylation_type=mode, chromosome_mapping=False,
                    nanotel_mapping=False, run_bam_methylation=enabled)
                self.assertEqual(result['has_methylation'], mode != 'none')

    def test_absent_modifications_do_not_enable_methylation(self):
        for modifications in (False,None):
            result = _derive_analysis_flags(bam_path='input', bam_is_aligned=False,
                bam_has_modifications=modifications, methylation_type='5mCG', chromosome_mapping=False,
                nanotel_mapping=False)
            self.assertFalse(result['has_methylation'])
            self.assertFalse(result['nanotel_mapping'])

    def test_fastq_flags_do_not_invent_bam_modifications(self):
        result = _derive_analysis_flags(bam_path='', bam_is_aligned=None, bam_has_modifications=None,
            methylation_type='none', chromosome_mapping=False, nanotel_mapping=True)
        self.assertFalse(result['has_methylation'])
        self.assertTrue(result['nanotel_mapping'])

    def test_workflow_routes_original_bam_for_aligned_and_unaligned_inputs(self):
        for aligned in (False,True):
            operator = object.__new__(WorkflowOperator)
            operator.context = self.context
            operator._log_inputs = Mock()
            operator._prepare_sequence_input = Mock(return_value=self.root/'detection_fastq')
            plan = plan_alignment(input_type='bam', mapping_requested=True, methylation_required=True,
                bams=(BamMetadata(self.source, 'barcode05', 4 if aligned else 0, 0 if aligned else 4,
                                  'coordinate', tuple(self.header().splitlines())),), reference=self.expected)
            operator.aligner = SimpleNamespace(plan_input=Mock(return_value=plan))
            operator._run_detection_and_alignment = Mock(return_value=True)
            operator.run_post_analysis = Mock(return_value=ProcessorResult(success=True))
            operator._log_methylation_outputs = Mock()
            operator._finish_success = Mock(return_value=True)
            self.assertTrue(operator.run_nanotel_workflow(str(self.source.parent.parent), 'human',
                            run_mapping=True, has_methylation=True, bam_is_aligned=aligned))
            kwargs = operator._run_detection_and_alignment.call_args.kwargs
            self.assertEqual(kwargs['alignment_input'], str(self.source.parent.parent))
            self.assertFalse(kwargs['subtelomeric'])
            self.assertEqual(kwargs['alignment_kwargs'], {'alignment_plan': plan})
            self.assertTrue(operator.run_post_analysis.call_args.kwargs['run_methylation'])

    def test_non_methylation_workflow_keeps_subtelomeric_mapping(self):
        operator = object.__new__(WorkflowOperator)
        operator.context = self.context
        operator._log_inputs = Mock()
        operator._prepare_sequence_input = Mock(return_value='saved_fastq')
        plan = plan_alignment(input_type='bam', mapping_requested=True, subtelomeric_queries=True,
            bams=(BamMetadata(self.source, 'barcode05', 0, 4),))
        operator.aligner = SimpleNamespace(plan_input=Mock(return_value=plan))
        operator._run_detection_and_alignment = Mock(return_value=True)
        operator.run_post_analysis = Mock(return_value=ProcessorResult(success=True))
        operator._finish_success = Mock(return_value=True)
        operator.run_nanotel_workflow(str(self.source.parent.parent), 'human', run_mapping=True)
        kwargs = operator._run_detection_and_alignment.call_args.kwargs
        self.assertTrue(kwargs['subtelomeric'])
        self.assertEqual(kwargs['alignment_input'], str(self.source.parent.parent))
        self.assertEqual(kwargs['alignment_kwargs'], {'alignment_plan': plan})

    def test_dictionary_hashes_ignore_fasta_wrapping_case_and_whitespace(self):
        self.assertEqual(self.expected['chr1_Head'],(8,hashlib.md5(b'ACGTCCGT').hexdigest()))
        compressed = self.root/'reference.fasta.gz'
        with gzip.open(compressed,'wb') as stream:
            stream.write(self.reference.read_bytes())
        self.assertEqual(fasta_dictionary(compressed), self.expected)

    def test_empty_duplicate_and_non_fasta_references_are_rejected(self):
        for content in ('', '>one\n', '>one\nAC\n>one\nGT\n', 'ACGT\n'):
            self.reference.write_text(content)
            with self.assertRaises(ValueError):
                fasta_dictionary(self.reference)

    def test_reference_scan_honors_cancellation(self):
        with self.assertRaises(WorkflowCancelled):
            fasta_dictionary(self.reference, Mock(side_effect=WorkflowCancelled()))

    def test_reference_identity_requires_matching_sequences_not_just_lengths(self):
        good = self.header()
        self.assertTrue(header_matches_reference(good,self.expected))
        self.assertFalse(header_matches_reference(self.header(False),self.expected))
        self.assertTrue(header_matches_reference(self.header(False),self.expected,require_digest=False))
        changed = good.replace(self.expected['chr1_Head'][1], '0'*32)
        self.assertFalse(header_matches_reference(changed,self.expected))
        self.assertFalse(header_matches_reference(changed,self.expected,require_digest=False))

    def test_invalid_incomplete_or_duplicate_bam_dictionary_is_rejected(self):
        header = self.header()
        for invalid in ('',header.replace('LN:8','LN:9'),header.replace('LN:8','LN:x'),
                        header.replace('chr1_Head','other'), '\n'.join(header.splitlines()[:2]),
                        header + header.splitlines()[1]+'\n'):
            with self.subTest(header=invalid):
                self.assertFalse(header_matches_reference(invalid,self.expected))

    def metadata(self, *, mapped=4, unmapped=0, header=None):
        return BamMetadata(self.source, 'barcode05', mapped, unmapped, 'coordinate',
                           tuple((header if header is not None else self.header()).splitlines()))

    def test_verified_alignment_is_reused_without_minimap(self):
        with patch('telotale.workflow.stages.aligner.inspect_alignment_bam', return_value=self.metadata()), \
             patch.object(self.aligner, '_align_one_file') as align, \
             patch('telotale.workflow.stages.aligner.link_source') as link, \
             patch.object(self.aligner, '_index_bam') as index:
            outputs = self.aligner._reuse_or_align_bams(self.source.parent.parent, 'human')
        align.assert_not_called()
        link.assert_called_once_with(self.source, outputs[0])
        index.assert_called_once_with(outputs[0])

    def test_truncated_capture_uses_complete_header_for_reference_identity(self):
        import json
        header_path = self.root / 'complete-header.log'
        header_path.write_text(self.header() + '@CO\tcomment\n' * 2000, encoding='utf-8')
        header = subprocess.CompletedProcess([], 0, 'comment\n', '')
        header.stdout_truncated = True
        header.stdout_log_path = header_path
        header.output_encoding = 'utf-8'
        counts = json.dumps({'QC-passed reads': {'primary': 4, 'primary mapped': 4, 'mapped': 4},
                             'QC-failed reads': {'primary': 0, 'primary mapped': 0, 'mapped': 0}})
        self.context.command_executor.execute.side_effect = [
            subprocess.CompletedProcess([], 0, '', ''), header, subprocess.CompletedProcess([], 0, counts, '')]
        with patch.object(self.aligner, '_align_one_file') as align, \
             patch('telotale.workflow.stages.aligner.link_source') as link, \
             patch.object(self.aligner, '_index_bam'):
            outputs = self.aligner._reuse_or_align_bams(self.source.parent.parent, 'human')
        align.assert_not_called()
        link.assert_called_once_with(self.source, outputs[0])

    def test_different_and_unverified_alignments_reuse_without_remapping(self):
        for header in (self.header(False), self.header().replace('chr1_Head', 'wrong')):
            with patch('telotale.workflow.stages.aligner.inspect_alignment_bam', return_value=self.metadata(header=header)), \
                 patch.object(self.aligner, '_align_one_file') as align, \
                 patch('telotale.workflow.stages.aligner.link_source') as link, \
                 patch.object(self.aligner, '_index_bam'):
                outputs = self.aligner._reuse_or_align_bams(self.source.parent.parent, 'human')
                align.assert_not_called()
                link.assert_called_once_with(self.source, outputs[0])
        self.assertEqual(self.source.read_bytes(), b'original BAM placeholder')

    def test_modkit_uses_original_bam_tags_without_an_unverified_fasta(self):
        with patch.object(mapping,'bam_has_modified_base_tags',return_value=True), \
             patch.object(mapping.subprocess,'run',side_effect=AssertionError('No unrelated reference lookup')), \
             patch.object(mapping,'run_command') as run:
            mapping.run_modkit_pileup(self.source,self.root/'local.bed',.75,.6,.8,120,reference_path=None)
        arguments = run.call_args.args[0]
        self.assertNotIn('--ref',arguments)
        self.assertIn(str(self.source),arguments)
        self.assertIn('C:0.75',arguments)

    def test_unmapped_input_alignment_requires_explicit_stage_request(self):
        with patch('telotale.workflow.stages.aligner.inspect_alignment_bam', return_value=self.metadata(mapped=0, unmapped=4)), \
             patch.object(self.aligner, '_align_one_file') as align, patch.object(self.aligner, '_index_bam'):
            skipped = self.aligner.plan_input(self.source.parent.parent, 'human', mapping_requested=False)
            self.assertFalse(skipped.mapping_enabled)
            self.aligner._reuse_or_align_bams(self.source.parent.parent, 'human')
        align.assert_called_once()

    def test_required_alignment_needs_minimap_and_cancellation_propagates(self):
        self.context.validate_tools.return_value = False
        with patch('telotale.workflow.stages.aligner.inspect_alignment_bam', return_value=self.metadata(mapped=0, unmapped=4)):
            with self.assertRaisesRegex(RuntimeError, 'samtools'):
                self.aligner._reuse_or_align_bams(self.source.parent.parent, 'human')
        self.context.command_executor.check_cancelled.side_effect = WorkflowCancelled()
        with self.assertRaises(WorkflowCancelled):
            self.aligner._reuse_or_align_bams(self.source.parent.parent, 'human')

    def test_modkit_receives_selected_reference_without_changing_cpg_or_thresholds(self):
        with patch.object(mapping,'bam_has_modified_base_tags',return_value=True), \
             patch.object(mapping.subprocess,'run',return_value=subprocess.CompletedProcess([],0,self.header(False),'')), \
             patch.object(mapping,'run_command') as run:
            mapping.run_modkit_pileup(self.source,self.root/'out.bed',.75,.6,.8,120,
                                      reference_path=self.reference)
        arguments = run.call_args.args[0]
        self.assertEqual(arguments[:4],['modkit','pileup','--ref',str(self.reference.resolve())])
        self.assertNotIn('--cpg',arguments)
        self.assertEqual(arguments[4:10],['--filter-threshold','C:0.75','--filter-threshold','G:0.6','--mod-threshold','m:0.8'])
        self.assertEqual(run.call_args.kwargs['timeout'],120)

    def test_modkit_rejects_incompatible_bam_before_pileup(self):
        with patch.object(mapping,'bam_has_modified_base_tags',return_value=True), \
             patch.object(mapping.subprocess,'run',return_value=subprocess.CompletedProcess([],0,self.header().replace('LN:8','LN:9'),'')), \
             patch.object(mapping,'run_command') as run:
            with self.assertRaisesRegex(RuntimeError,'does not match'):
                mapping.run_modkit_pileup(self.source,self.root/'out.bed',.75,.75,.75,120,
                                          reference_path=self.reference)
        run.assert_not_called()

    def test_legacy_pileup_call_stays_compatible_and_missing_tags_skip(self):
        with patch.object(mapping,'bam_has_modified_base_tags',return_value=True),patch.object(mapping,'run_command') as run:
            mapping.run_modkit_pileup(self.source,self.root/'out.bed',.75,.75,.75,120)
        self.assertNotIn('--ref',run.call_args.args[0])
        with patch.object(mapping,'bam_has_modified_base_tags',return_value=False),patch.object(mapping,'run_command') as run:
            self.assertIsNone(mapping.run_modkit_pileup(self.source,self.root/'out.bed',.75,.75,.75,120,
                             reference_path=self.root/'missing.fasta'))
        run.assert_not_called()


if __name__ == '__main__':
    unittest.main()
