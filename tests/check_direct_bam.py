"""Direct BAM regression checks against the established Samtools FASTQ route.

Run explicitly: python -m unittest tests.check_direct_bam -v
Samtools is required for the integration checks; fixtures are always temporary.
"""
import gzip
import hashlib
import io
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parents[1]
from telotale.analysis.nanotel.bam_input import iter_bam_records
from telotale.analysis.nanotel.nanotel import iter_records
from telotale.workflow.stages.nanotel import NanoTelProcessor
from telotale.workflow.stages.aligner import AlignmentProcessor
from telotale.application.orchestrator import WorkflowOperator
from telotale.analysis.inputs.barcodes import BarcodeManager
from telotale.application.stages import ProcessorResult


class DirectBamChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='telotale-direct-bam-')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.context = SimpleNamespace(logger=Mock(), validate_tools=Mock(return_value=True),
            barcode_manager=BarcodeManager(),
            config_manager=SimpleNamespace(get_nanotel_params=lambda: {'summary_only':False}),
            path_manager=SimpleNamespace(get_nanotel_output_dir_path=lambda:self.root/'out',
                get_barcode_nanotel_dir=lambda barcode:self.root/'out'/barcode,
                get_aligned_dir_path=lambda:self.root/'aligned'))
        self.processor = NanoTelProcessor(self.context)

    def bam(self, records, name='input/barcode05/source.bam'):
        if not shutil.which('samtools'):
            self.skipTest('Samtools not on PATH')
        target = self.root/name
        target.parent.mkdir(parents=True, exist_ok=True)
        sam = target.with_suffix('.sam')
        with sam.open('w') as stream:
            stream.write('@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:chr1\tLN:100000\n')
            for label, flag, sequence in records:
                unmapped = flag & 4
                fields = [label,str(flag),'*' if unmapped else 'chr1',
                    '0' if unmapped else '100','0' if unmapped else '60',
                    '*' if sequence=='*' or unmapped else f'{len(sequence)}M',
                    '*','0','0',sequence,'*' if sequence=='*' else 'I'*len(sequence)]
                if sequence != '*':
                    fields += ['MM:Z:C+m;','ML:B:C','MN:i:'+str(len(sequence))]
                stream.write('\t'.join(fields)+'\n')
        subprocess.run(['samtools','view','-b','-o',str(target),str(sam)],
                       check=True,capture_output=True)
        return target

    def fastq(self, bam):
        target = bam.parent/'legacy.fastq'
        with target.open('wb') as stream:
            subprocess.run(['samtools','fastq',str(bam)],stdout=stream,
                           stderr=subprocess.PIPE,check=True)
        return target

    def test_matches_legacy_fastq_orientation_and_excludes_extra_alignments(self):
        records=[('forward',0,'CCCTAANRYKMSWBDHVACGT'),
                 ('reverse',16,'TTAGGGACGTRYSWKMBDHVN'),
                 ('unmapped',4,'CCCTAACCCTAA'),('secondary',256,'ACGT'),
                 ('supplementary',2048,'TGCA')]
        bam=self.bam(records)
        original=hashlib.sha256(bam.read_bytes()).digest()
        observed=list(iter_bam_records(bam))
        self.assertEqual(observed,list(iter_records([str(self.fastq(bam))],'fastq')))
        self.assertEqual([name for name,seq in observed],['forward','reverse','unmapped'])
        self.assertEqual(hashlib.sha256(bam.read_bytes()).digest(),original)
        header=subprocess.check_output(['samtools','view',str(bam)],text=True)
        self.assertIn('MM:Z:C+m;',header)
        self.assertIn('MN:i:',header)

    def test_missing_sequence_is_skipped_with_warning(self):
        bam=self.bam([('missing',4,'*'),('present',4,'ACGT')])
        with patch('sys.stderr',new_callable=io.StringIO) as error:
            self.assertEqual(list(iter_bam_records(bam)),[('present','ACGT')])
        self.assertIn('skipped 1 primary',error.getvalue())

    def test_distinct_primary_records_with_same_name_are_not_dropped(self):
        bam=self.bam([('same',4,'ACGT'),('same',4,'TGCA')])
        self.assertEqual(list(iter_bam_records(bam)),[('same','ACGT'),('same','TGCA')])

    def test_header_only_bam_contains_zero_reads(self):
        self.assertEqual(list(iter_bam_records(self.bam([]))),[])

    def test_paired_end_input_is_explicitly_rejected(self):
        bam=self.bam([('paired',77,'ACGT')])
        with self.assertRaisesRegex(ValueError,'single-end'):
            list(iter_bam_records(bam))

    def test_corrupt_input_is_not_reported_as_empty_success(self):
        if not shutil.which('samtools'):
            self.skipTest('Samtools not on PATH')
        bad=self.root/'broken.bam';bad.write_bytes(b'not a BAM file')
        with self.assertRaisesRegex(RuntimeError,'Could not read BAM'):
            list(iter_bam_records(bad))

    def test_missing_samtools_has_clear_error(self):
        with patch('telotale.analysis.nanotel.bam_input.shutil.which',return_value=None):
            with self.assertRaisesRegex(RuntimeError,'requires samtools'):
                list(iter_bam_records('unused.bam'))

    def test_early_close_terminates_decoder(self):
        process=Mock(stdout=iter(['read\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n']),
                     stderr=io.StringIO(),poll=Mock(return_value=None))
        process.stdout=io.StringIO('read\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n')
        with patch('telotale.analysis.nanotel.bam_input.shutil.which',return_value='samtools'), \
             patch('telotale.analysis.nanotel.bam_input.subprocess.Popen',return_value=process):
            reader=iter_bam_records('unused.bam')
            self.assertEqual(next(reader),('read','ACGT'))
            reader.close()
        process.terminate.assert_called_once()
        self.assertTrue(process.stdout.closed)
        self.assertTrue(process.stderr.closed)

    def test_root_folder_and_single_file_have_same_barcode(self):
        bam=self.bam([('one',4,'ACGT')])
        for source in (bam,bam.parent,bam.parent.parent):
            task,=self.processor._create_barcode_tasks(str(source))
            self.assertEqual(task['barcode'],'barcode05')
            self.assertEqual(task['input_format'],'bam')
            self.assertEqual(task['file_count'],1)
            self.assertIsNone(task['total_chunks'])

    def test_mixed_format_is_rejected_before_double_counting(self):
        bam=self.bam([('one',4,'ACGT')])
        self.fastq(bam)
        with self.assertRaisesRegex(ValueError,'Mixed BAM and FASTQ'):
            self.processor._create_barcode_tasks(str(bam.parent))

    def test_duplicate_barcode_folders_and_unassigned_files_rejected(self):
        bam=self.bam([('one',4,'ACGT')])
        other=bam.parent.parent/'barcode5';other.mkdir()
        shutil.copyfile(bam,other/'copy.bam')
        with self.assertRaisesRegex(ValueError,'both resolve to barcode05'):
            self.processor._create_barcode_tasks(str(bam.parent.parent))
        shutil.rmtree(other)
        shutil.copyfile(bam,bam.parent.parent/'loose.bam')
        with self.assertRaisesRegex(ValueError,'Unassigned NanoTel'):
            self.processor._create_barcode_tasks(str(bam.parent.parent))

    def test_multiple_bams_and_unclassified_input(self):
        bam=self.bam([('one',4,'ACGT')])
        shutil.copyfile(bam,bam.parent/'second.bam')
        unclassified=bam.parent.parent/'unclassified';unclassified.mkdir()
        shutil.copyfile(bam,unclassified/'excluded.bam')
        task,=self.processor._create_barcode_tasks(str(bam.parent.parent))
        self.assertEqual(task['file_count'],2)

    def test_bam_workflow_does_not_invoke_converter(self):
        bam=self.bam([('one',4,'ACGT')])
        operator=object.__new__(WorkflowOperator)
        operator.context=self.context
        operator.demuxer=Mock(_is_fastq_file=lambda p:p.suffix=='.fastq')
        operator._run_step=Mock(side_effect=AssertionError('Conversion must not run'))
        self.assertEqual(operator._prepare_sequence_input(str(bam.parent.parent)),str(bam.parent.parent))
        self.assertEqual(operator._prepare_sequence_input(str(bam)),str(bam))

    def test_pod5_analysis_reuses_demultiplexed_bam(self):
        operator=object.__new__(WorkflowOperator)
        operator.context=SimpleNamespace(logger=Mock(), config_manager=SimpleNamespace(
            get_basecalling_params=lambda:{'modified_bases':'5mCG','kit_name':'kit'},
            get_demuxing_params=lambda:{'kit_name':'kit'}))
        operator.basecaller=Mock();operator.demuxer=Mock()
        operator._run_step=Mock(side_effect=[ProcessorResult(success=True,output_paths={'bam':self.root/'raw.bam'}),
            ProcessorResult(success=True,output_paths={'output_dir':self.root/'demux'})])
        result=operator._basecall_and_demultiplex('signals','human',False)
        self.assertEqual(result,self.root/'demux')
        self.assertEqual([call.args[0] for call in operator._run_step.call_args_list],['basecaller','demuxer'])

    def test_fastq_inputs_do_not_require_samtools(self):
        source=self.root/'fastq/barcode01';source.mkdir(parents=True)
        (source/'read.fastq').write_text('@read\nACGT\n+\nIIII\n')
        self.assertTrue(self.processor.validate_inputs(str(source)))
        self.context.validate_tools.assert_not_called()
        task,=self.processor._create_barcode_tasks(str(source.parent))
        self.assertEqual(task['input_format'],'fastq')
        self.assertEqual(task['total_chunks'],1)

    def test_alignment_single_file_uses_local_barcode(self):
        bam=self.bam([('one',4,'ACGT')])
        aligner=AlignmentProcessor(self.context)
        self.assertEqual(aligner._alignment_tasks(bam,'bam',[{'barcode':'barcode05','input_dir':bam}]),
                         [('barcode05',bam)])

    def test_full_and_summary_engine_outputs_equal_fastq(self):
        canonical='CCCTAA'*170
        variants='CCCTAAG'*4+'AACCGC'*4
        sequences=[canonical+'ACGT'*60,canonical[:600]+variants+canonical[600:]+'ACGT'*50,
                   canonical+'ACGT'*15,'ACGT'*140,canonical+'N'*20]
        complement=str.maketrans('ACGT','TGCA')
        bam=self.bam([(f'read{i}',16 if i%2 else 4,
            seq.translate(complement)[::-1] if i%2 else seq) for i,seq in enumerate(sequences)])
        fastq=self.fastq(bam)
        for summary in (False,True):
            outputs=[]
            for fmt,source in [('fastq',fastq),('bam',bam)]:
                out=self.root/f'{summary}-{fmt}';out.mkdir()
                command=[sys.executable,'-m','telotale.analysis.nanotel','-i',str(source),
                    '--format',fmt,'--barcode','barcode05','--save_path',str(out),
                    '--patterns','CCCTAA','--max_mismatch','1','--tvr_patterns','CCCTAAG AACCGC',
                    '--tsq_pattern','AACCGC','--workers','1','--no_plots','--include_km',
                    '--subtelomeric_output',str(out/'cuts.fasta')]
                if summary:command+=['--summary_only']
                subprocess.run(command,cwd=ROOT,check=True,capture_output=True,text=True)
                contents={}
                for file in out.rglob('*'):
                    if not file.is_file() or file.suffix not in ('.csv','.json','.gz','.fasta'):
                        continue
                    data=gzip.decompress(file.read_bytes()) if file.suffix=='.gz' else file.read_bytes()
                    # Source manifests include the selected input path, unlike biological results.
                    if file.name=='report_sources.json':continue
                    contents[str(file.relative_to(out))]=data
                outputs.append(contents)
            self.assertTrue(outputs[0])
            self.assertEqual(outputs[0],outputs[1])


class BasecallingSequenceRoutingChecks(unittest.TestCase):
    """The remaining basecalling entry points must consume native outputs."""

    def operator(self, modifications='5mCG', kit='kit', no_trim=True):
        operator=object.__new__(WorkflowOperator)
        operator.context=SimpleNamespace(logger=Mock(), config_manager=SimpleNamespace(
            get_basecalling_params=lambda:{'modified_bases':modifications, 'kit_name':kit,
                                           'no_trim':no_trim},
            get_demuxing_params=lambda:{'kit_name':kit}))
        operator.basecaller=Mock();operator.demuxer=Mock()
        operator._log_inputs=Mock()
        return operator

    def native_steps(self, operator, fmt='bam'):
        operator._run_step=Mock(side_effect=[
            ProcessorResult(success=True,output_paths={fmt:Path('native source.'+fmt)}),
            ProcessorResult(success=True,output_paths={'output_dir':Path('demultiplexed reads')})])

    def test_native_format_is_retained_for_each_configuration(self):
        for modifications,aligned,require_bam,fmt in [
            ('5mCG',False,False,'bam'),('',True,False,'bam'),
            ('',False,True,'bam'),('',False,False,'fastq')]:
            with self.subTest(modifications=modifications,aligned=aligned,require_bam=require_bam):
                operator=self.operator(modifications)
                self.native_steps(operator,fmt)
                result=operator._basecall_and_demultiplex('signals','human',aligned,require_bam)
                self.assertEqual(result,Path('demultiplexed reads'))
                calls=operator._run_step.call_args_list
                self.assertEqual([call.args[0] for call in calls],['basecaller','demuxer'])
                self.assertEqual(calls[0].kwargs['emit_fastq'],fmt=='fastq')
                self.assertEqual(calls[1].args[3],str(Path('native source.'+fmt)))
                self.assertEqual(calls[1].kwargs,{'input_format':'fastq'} if fmt=='fastq' else {})

    def test_basecalling_only_keeps_bam_after_demultiplexing(self):
        operator=self.operator()
        self.native_steps(operator)
        self.assertTrue(operator.run_basecalling('signals','human'))
        self.assertEqual([call.args[0] for call in operator._run_step.call_args_list],
                         ['basecaller','demuxer'])

    def test_complete_pod5_workflow_routes_native_output_to_analysis(self):
        for methylation in (False,True):
            with self.subTest(methylation=methylation):
                operator=self.operator()
                self.native_steps(operator)
                from telotale.workflow.alignment_policy import plan_alignment
                operator.aligner = Mock()
                operator.aligner.plan_input = Mock(return_value=plan_alignment(input_type='fastq',
                    mapping_requested=True, subtelomeric_queries=not methylation))
                operator._run_detection_and_alignment=Mock(return_value=True)
                operator.run_post_analysis=Mock(return_value=ProcessorResult(success=True))
                operator._log_methylation_outputs=Mock()
                operator._finish_success=Mock(return_value=True)
                self.assertTrue(operator.run_pod5_workflow('signals','human',
                    run_mapping=True,methylation_enabled=methylation))
                analysis=operator._run_detection_and_alignment.call_args
                self.assertEqual(analysis.args[0],str(Path('demultiplexed reads')))
                self.assertEqual(analysis.kwargs['alignment_input'],str(Path('demultiplexed reads')))
                self.assertEqual(analysis.kwargs['subtelomeric'],not methylation)

    def test_native_step_failures_stop_without_requesting_another_format(self):
        for outcomes in ([None],[ProcessorResult(success=True,output_paths={'bam':Path('reads.bam')}),None]):
            operator=self.operator()
            operator._run_step=Mock(side_effect=outcomes)
            self.assertIsNone(operator._basecall_and_demultiplex('signals','human',False))
            self.assertEqual(operator._run_step.call_count,len(outcomes))

    def test_direct_fastq_pipe_is_preserved_when_trimming(self):
        operator=self.operator(modifications='',no_trim=False)
        operator._run_step=Mock(return_value=ProcessorResult(success=True,
            output_paths={'output_dir':Path('native fastq')}))
        self.assertEqual(operator._basecall_and_demultiplex('signals','human',False),Path('native fastq'))
        call=operator._run_step.call_args
        self.assertEqual(call.args[0],'demuxer')
        self.assertEqual(call.kwargs['input_format'],'fastq')
        self.assertTrue(call.kwargs['classified'])
        self.assertEqual(call.kwargs['upstream_command'],operator.basecaller.build_classified_stream.return_value)

    def test_unbarcoded_basecalling_still_returns_original_bam(self):
        operator=self.operator(kit=None)
        operator._run_step=Mock(return_value=ProcessorResult(success=True,
            output_paths={'bam':Path('unbarcoded.bam')}))
        self.assertTrue(operator.run_basecalling('signals','human'))
        operator._run_step.assert_called_once_with('basecaller','Basecalling',operator.basecaller,
                                                   'signals','human',False)


if __name__=='__main__':
    unittest.main()
