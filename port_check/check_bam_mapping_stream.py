"""Mapping BAM scans keep only read IDs and stop tag probes on the first hit."""
from pathlib import Path
import io
import shutil
import subprocess
import sys
import tempfile
import tracemalloc
import unittest
from unittest.mock import Mock,patch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from dorado_workflow.post_analysis import mapping


class Records:
    def __init__(self,rows):self.rows=iter(rows);self.closed=False;self.count=0
    def __iter__(self):return self
    def __next__(self):
        value=next(self.rows);self.count+=1;return value
    def close(self):self.closed=True
    def read(self,*args):raise AssertionError('Whole BAM output must not be buffered')


class BamMappingStreamChecks(unittest.TestCase):
    def process(self,rows,status=0,errors='',running=False):
        return Mock(stdout=Records(rows),stderr=io.StringIO(errors),
                    wait=Mock(return_value=status),poll=Mock(return_value=None if running else status))

    def test_names_keep_first_seen_order_and_header_mapping_mode(self):
        process=self.process(['@HD\tVN:1.6\n','@CO\tmapping_mode=subtelomeric;source=NanoTel\n',
            'second\t4\t*\n','first\t256\t*\n','second\t0\t*\n'])
        with patch.object(mapping.subprocess,'Popen',return_value=process),patch.object(mapping.subprocess,'run',side_effect=AssertionError('Must stream')):
            self.assertEqual(mapping.get_bam_read_ids('source.bam'),(['second','first'],True))
        self.assertTrue(process.stdout.closed)
        self.assertTrue(process.stderr.closed)

    def test_failed_decoder_does_not_return_partial_ids(self):
        process=self.process(['partial\t4\t*\n'],status=1,errors='broken compressed block\n')
        with patch.object(mapping.subprocess,'Popen',return_value=process):
            with self.assertRaisesRegex(RuntimeError,'Failed to extract read IDs.*broken compressed block'):
                mapping.get_bam_read_ids('broken.bam')

    def test_memory_failure_closes_decoder_without_returning_partial_ids(self):
        def interrupted_records():
            yield 'partial\t4\t*\n'
            raise MemoryError('simulated allocation failure')
        process=self.process(interrupted_records(),running=True)
        with patch.object(mapping.subprocess,'Popen',return_value=process):
            with self.assertRaisesRegex(RuntimeError,'Not enough memory.*mapping was not completed'):
                mapping.get_bam_read_ids('large.bam')
        process.terminate.assert_called_once()
        self.assertTrue(process.stdout.closed)
        self.assertTrue(process.stderr.closed)

    def test_large_auxiliary_payloads_are_not_accumulated(self):
        payload='C'*131072
        process=self.process((f'read{i}\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\tMM:Z:{payload}\n' for i in range(1000)))
        with patch.object(mapping.subprocess,'Popen',return_value=process):
            tracemalloc.start()
            try:
                ids,subtelomeric=mapping.get_bam_read_ids('large.bam')
                peak=tracemalloc.get_traced_memory()[1]
            finally:tracemalloc.stop()
        self.assertEqual(len(ids),1000)
        self.assertFalse(subtelomeric)
        self.assertLess(peak,3*1024*1024)

    def test_tag_probe_closes_decoder_after_first_modified_read(self):
        process=self.process(['read1\t4\t*\tMM:Z:C+m,0;\n','read2\t4\t*\n'],running=True)
        with patch.object(mapping.subprocess,'Popen',return_value=process):
            self.assertTrue(mapping.bam_has_modified_base_tags('modified.bam'))
        self.assertEqual(process.stdout.count,1)
        process.terminate.assert_called_once()
        self.assertTrue(process.stdout.closed)

    def test_tag_probe_supports_legacy_tags_and_absent_tags(self):
        for tags,expected in [('Mm:Z:C+m,0;',True),('Ml:B:C,255',True),('ML:B:C,255',True),('NM:i:0',False)]:
            with self.subTest(tags=tags),patch.object(mapping.subprocess,'Popen',return_value=self.process(['read\t4\t*\t'+tags+'\n'])):
                self.assertEqual(mapping.bam_has_modified_base_tags('source.bam'),expected)

    def test_failed_tag_probe_keeps_existing_warning_and_fallback(self):
        process=self.process([],status=1,errors='bad BAM\n')
        with patch.object(mapping.subprocess,'Popen',return_value=process),patch.object(mapping,'log_message') as log:
            self.assertTrue(mapping.bam_has_modified_base_tags('broken.bam'))
        self.assertEqual(log.call_args.args[1],'WARNING')
        self.assertIn('bad BAM',log.call_args.args[0])

    @unittest.skipUnless(shutil.which('samtools'),'Samtools not on PATH')
    def test_real_bam_matches_original_capture_algorithm(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);sam=root/'source.sam';bam=root/'source.bam'
            sam.write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@CO\tmapping_mode=subtelomeric\n'
                'read2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tMM:Z:C+m,0;\tML:B:C,255\n'
                'read1\t4\t*\t0\t0\t*\t*\t0\t0\tTTAA\tIIII\n'
                'read2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n')
            subprocess.run(['samtools','view','-b','-o',str(bam),str(sam)],check=True,capture_output=True)
            old=subprocess.check_output(['samtools','view','-h',str(bam)],text=True)
            expected=list(dict.fromkeys(line.split('\t',1)[0] for line in old.splitlines() if not line.startswith('@')))
            self.assertEqual(mapping.get_bam_read_ids(bam),(expected,True))
            self.assertTrue(mapping.bam_has_modified_base_tags(bam))


if __name__=='__main__':unittest.main()
