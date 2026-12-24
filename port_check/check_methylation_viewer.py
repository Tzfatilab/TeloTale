"""Execute the standalone viewer's filter logic with Node, without a browser.

This is a JavaScript unit test with a minimal DOM/Plotly stub, not a replacement
for browser visual/export checks. It covers safe labels and current-view data.

Node.js is found from --node, the TELOTALE_NODE environment variable, PATH or
common install folders. Without it the Python half (viewer written, labels kept
inside their script) still runs and the JavaScript half is reported as skipped.
"""
import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile
from html.parser import HTMLParser
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from dorado_workflow.post_analysis.methylation_plots import write_interactive_plot

class Scripts(HTMLParser):
 def __init__(self):super().__init__();self.scripts=[];self.active=False
 def handle_starttag(self,tag,attrs):
  if tag=='script':self.active=True;self.scripts.append('')
 def handle_endtag(self,tag):
  if tag=='script':self.active=False
 def handle_data(self,data):
  if self.active:self.scripts[-1]+=data


def find_node(explicit=None):
 """Return a Node.js executable, or None when none is installed."""
 if explicit:
  if not Path(explicit).is_file():raise SystemExit(f'--node {explicit}: no such file')
  return explicit
 named=os.environ.get('TELOTALE_NODE')
 if named:
  if not Path(named).is_file():raise SystemExit(f'TELOTALE_NODE={named}: no such file')
  return named
 found=shutil.which('node') or shutil.which('nodejs')
 if found:return found
 # GUI-launched shells often lack these folders on PATH.
 home=Path.home()
 patterns=['/opt/homebrew/bin/node','/usr/local/bin/node',str(home/'.volta/bin/node'),
           str(home/'.nvm/versions/node/*/bin/node'),str(home/'micromamba/envs/*/bin/node'),
           str(home/'miniforge3/bin/node'),str(home/'miniforge3/envs/*/bin/node'),
           os.path.expandvars(r'%ProgramFiles%\nodejs\node.exe')]
 for pattern in patterns:
  matches=sorted(glob.glob(pattern))
  if matches:return matches[-1]
 return None


def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--node',default=None,help='Node.js executable (default: TELOTALE_NODE, PATH, common install folders)')
 args=parser.parse_args()
 node=find_node(args.node)
 label='DATA STYLES </script><script>untrusted</script>'
 rows=[dict(chromosome=chromosome,start_pos=position,fraction_modified=fraction,score=score,strand='+',Ncanonical=1,Nmod=1,barcode='barcode01',cell_line=cell)
  for chromosome,position,fraction,score,cell in [('chr1',10,.125,10,label),('chr1',20,.5,None,'Sample B'),('chr2',30,.875,20,label),('chr2',40,.75,30,'Sample B')]]
 with tempfile.TemporaryDirectory(prefix='telotale-methylation-viewer-') as tmp:
  tmp=Path(tmp);html=tmp/'viewer.html';write_interactive_plot(rows,html)
  document=html.read_text(encoding='utf-8');parsed=Scripts();parsed.feed(document)
  scripts=[s for s in parsed.scripts if s.lstrip().startswith('const rows=')]
  assert len(scripts)==1
  (tmp/'logic.js').write_text(scripts[0],encoding='utf-8')
  assert 'Save PNG' in document and 'Save interactive HTML' in document
  test="""
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const options=[{value:'0',selected:false},{value:'1',selected:false}];
const cell={options,addEventListener(){}};
Object.defineProperty(cell,'selectedOptions',{get:()=>options.filter(o=>o.selected)});
const chromosome={value:'0',addEventListener(){}}, heading={}, graph={}, calls=[];
const context={document:{getElementById:id=>({'chromosome':chromosome,'cell-lines':cell,'methylation-plot':graph})[id],querySelector:()=>heading},
 Plotly:{react:async(g,data,layout,config)=>{calls.push({data,layout,config});}},console};
vm.createContext(context);
vm.runInContext(fs.readFileSync(process.argv[2],'utf8'),context);
(async()=>{
 await new Promise(resolve=>setImmediate(resolve));
 assert.equal(calls.at(-1).data.length,2);
 assert.equal(calls.at(-1).data[0].name,'DATA STYLES </script><script>untrusted</script>');
 assert.equal(calls.at(-1).data[0].customdata[0][3],12.5);
 chromosome.value='1';options[1].selected=false;await context.render();
 assert.equal(calls.at(-1).data.length,1);assert.deepEqual(Array.from(calls.at(-1).data[0].x),[30]);
 assert.deepEqual(Array.from(calls.at(-1).data[0].y),[.875]);
 assert.equal(heading.textContent,'Methylation profiles - chr2');
 assert.equal(calls.at(-1).config.displayModeBar,'hover');
 options[0].selected=false;await context.render();
 assert.equal(calls.at(-1).data.length,0);assert.equal(calls.at(-1).layout.annotations[0].text,'No sites selected');
 console.log('PASS: safe embedded labels, chromosome/cell-line filters, current-view trace data, rounded hover values, export title context and empty selection.');
})().catch(error=>{console.error(error);process.exitCode=1});
"""
  (tmp/'test.cjs').write_text(test,encoding='utf-8')
  if node is None:
   print('PASS (Python half): viewer written, embedded labels stay inside their script.')
   print('SKIP (JavaScript half): Node.js not found; install it or pass --node / set TELOTALE_NODE.')
   return
  subprocess.run([node,str(tmp/'test.cjs'),str(tmp/'logic.js')],check=True)

if __name__=='__main__':main()
