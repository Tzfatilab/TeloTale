"""Methylation must join flat Summary exports to their barcode BAMs."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dorado_workflow.post_analysis import mapping
from dorado_workflow.post_analysis.util import extract_barcode_from_path


class FlatSummaryMethylation(unittest.TestCase):
    def test_flat_summary_and_full_layout_identify_the_same_barcode(self):
        for path in ('nanotel/filtered_summaryBARCODE06.csv',
                     'nanotel/filtered_summary_barcode6.csv',
                     'nanotel/filtered_summary-BC006.csv',
                     'nanotel/barcode06/filtered_summary.csv'):
            with self.subTest(path=path):
                self.assertEqual(extract_barcode_from_path(path), 'barcode06')
        self.assertIsNone(extract_barcode_from_path('nanotel/notbarcode06_summary.csv'))

    def test_mapping_receives_the_actual_flat_retained_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); nanotel=root/'nanotel'; nanotel.mkdir()
            (nanotel/'barcode06_summary.csv').write_text('read_id\nread1\n')
            retained=nanotel/'filtered_summaryBARCODE06.csv'
            retained.write_text('read_id\n')  # Zero passing reads is a valid selection.
            config={'nanotel_input_dir':str(nanotel),'filtered_nanotel_dir':str(nanotel),
                    'bam_dir':str(root/'bam'),'alignment_summary_path':str(root/'alignments.txt'),
                    'output_dir':str(root/'mapping'),'run_modkit_pileup':True}
            def process(configs, alignment):
                self.assertEqual(Path(configs[0]['retained_nanotel_path']), retained)
                return {'status':'empty'}
            with patch.object(mapping,'find_barcode_bam_files',return_value=[{'barcode':'barcode06','bam_path':'input.bam'}]), \
                 patch.object(mapping,'load_alignment_summary',return_value=[]), \
                 patch.object(mapping,'process_barcode',side_effect=process) as called:
                result=mapping.run(config)
                called.assert_called_once()
                self.assertEqual(result['skipped'],['barcode06'])
                # Two retained populations must still be rejected as ambiguous.
                (nanotel/'filtered_summary_barcode06.csv').write_text('read_id\n')
                with self.assertRaisesRegex(ValueError,'one retained NanoTel summary'):
                    mapping.run(config)


if __name__=='__main__':
    unittest.main(verbosity=2)
