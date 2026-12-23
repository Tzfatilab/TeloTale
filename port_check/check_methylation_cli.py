"""Check R/Python modkit arguments and the Python methylation pipeline wiring.

External pileup is captured, not executed: a real modkit binary is not needed.
The pipeline integration uses real BED processing and controlled mapping output.
"""
import json
import shutil
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from dorado_workflow.post_analysis import mapping, pipeline
from port_check.check_methylation_port import record,write_bed
from dorado_workflow.processors.post_analyzer import PostAnalyzer


def main():
 assert PostAnalyzer.choose_engine({'engine':'r'},True)[0]=='python'
 with tempfile.TemporaryDirectory(prefix='telotale-methylation-cli-') as tmp:
  base=Path(tmp);bam=base/'input with spaces.bam';bam.touch()
  cases=[dict(bam=str(bam),bed=str(base/f'pileup-barcode01-{i}.bed'),c=c,g=g,m=m,timeout=timeout)
         for i,(c,g,m,timeout) in enumerate([(0.,.5,1.,120),(.75,.75,.75,900),(.2,.9,.95,180)])]
  (base/'cases.json').write_text(json.dumps(cases),encoding='utf-8')
  subprocess.run([shutil.which('Rscript') or r'C:\Program Files\R\R-4.3.1\bin\Rscript.exe',str(ROOT/'port_check/modkit_command_oracle.R'),str(ROOT/'dorado_workflow/r_analysis'),str(base/'cases.json'),str(base/'r.json')],check=True)
  references=json.loads((base/'r.json').read_text())
  for case,reference in zip(cases,references):
   with patch.object(mapping,'bam_has_modified_base_tags',return_value=True),patch.object(mapping,'run_command') as run:
    result=mapping.run_modkit_pileup(case['bam'],case['bed'],case['c'],case['g'],case['m'],case['timeout'])
    arguments=run.call_args.args[0]
    assert arguments==shlex.split(reference['command']),(arguments,reference)
    assert run.call_args.kwargs['timeout']==reference['timeout']
    assert result==case['bed']
  with patch.object(mapping,'bam_has_modified_base_tags',return_value=False),patch.object(mapping,'run_command') as run:
   assert mapping.run_modkit_pileup(str(bam),str(base/'empty.bed'),.75,.75,.75,120) is None
   run.assert_not_called()
  config={'base_output_dir':str(base),'reports_dir':str(base/'reports'),'stop_on_error':True,
   'run_nanotel_analysis':False,'run_mapping_analysis':True,'run_methylation_analysis':True,
   'nanotel_analysis':{'input_dir':str(base/'nanotel'),'output_dir':str(base/'nanotel'),'summary_only':True},
   'mapping_analysis':{'output_dir':str(base/'mapping')},
   'methylation_analysis':{'output_dir':str(base/'methylation'),'create_plots':False,'create_original_interactive':False,'create_shiny_app':False}}
  cfg=base/'config.json';cfg.write_text(json.dumps(config),encoding='utf-8')
  def mapped(section):
   assert section['run_modkit_pileup'] is True
   folder=Path(section['output_dir']);folder.mkdir()
   write_bed(folder/'pileup-barcode01.bed',[record(10),record(149999,'-',.8),record(8000)])
   (folder/'mappedBARCODE01_combined.csv').write_text('read_id\nread1\n')
  with patch.object(mapping,'run',side_effect=mapped),patch('subprocess.run',side_effect=AssertionError('Python methylation must not launch R')):
   result=pipeline.main(str(cfg),'integration')
  assert result['methylation']=={'processed_files':1,'total_sites':2},result
  assert (base/'methylation/processed_data/interactive_methylation_data.json').exists()
  assert not list((base/'methylation').rglob('*.rds'))
  with patch.object(mapping,'run'),patch.object(pipeline.methylation,'run',return_value=None):
   empty_result=pipeline.main(str(cfg),'empty-integration')
  assert empty_result['methylation']=={'processed_files':0,'total_sites':0},empty_result
  print('PASS: exact R/Python modkit argument/timeout parity, missing-tag skip, and pipeline mapping-to-methylation integration without R subprocesses.')

if __name__=='__main__':main()
