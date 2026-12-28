"""Reference-bound genomic rendering: offline data, exact coordinates, no inferred builds."""
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from telotale.infrastructure.external_tools.ncbi_metadata import parse_cytobands, retrieve_assembly
from telotale.storage.reference_metadata import bam_dictionary, reference_metadata, resolve_sequences


def assembly():
    return dict(accession='GCF_000001405.40', name='Declared test assembly', sequences={
        'NC_000001.11': dict(accession='NC_000001.11', name='chr1', aliases=['chr1','1','NC_000001.11'],
                             length=1000, bands=[], role='assembled-molecule', topology='linear')})


class GenomicMappingChecks(unittest.TestCase):
    def test_gdp_coordinates_and_staining_are_exact(self):
        text='#chromosome\tarm\tband\tiscn_start\tiscn_stop\tbp_start\tbp_stop\tstain\tdensity\n'
        text+='contig-A\tp\t1\t0\t50\t1\t100\tgpos\t75\ncontig-A\tq\t1\t50\t100\t101\t200\tacen\t\n'
        values=parse_cytobands(text)['contig-A']
        self.assertEqual(values[0],dict(start=0,end=100,name='p1',arm='p',stain='gpos75'))
        self.assertEqual(values[1]['start'],100)
        self.assertNotIn('contig-A',parse_cytobands(text.replace('101\t200','100\t200')))

    def test_species_and_generic_names_never_establish_reference_identity(self):
        values=resolve_sequences({'chr1':1000,'Head':1000,'scaffold-x':10},assembly())
        self.assertTrue(all(v['accession'] is None for v in values.values()))
        self.assertEqual(values['chr1']['bands'],[])

    def test_versioned_sequence_names_require_matching_lengths(self):
        self.assertEqual(resolve_sequences({'NC_000001.11':1000},assembly())['NC_000001.11']['accession'],'NC_000001.11')
        self.assertIsNone(resolve_sequences({'NC_000001.11':999},assembly())['NC_000001.11']['accession'])
        self.assertIsNone(resolve_sequences({'NC_000001.12':1000},assembly())['NC_000001.12']['accession'])

    def test_explicit_segments_support_nonstandard_names_and_reversal(self):
        segment={'subtelo-tail':dict(accession='NC_000001.11',start=800,end=1000,reverse=True)}
        local=resolve_sequences({'subtelo-tail':200},assembly(),segment,reference_bound=True)['subtelo-tail']
        self.assertEqual((local['offset'],local['local_length'],local['length'],local['reverse']),(800,200,1000,True))
        self.assertIsNone(resolve_sequences({'subtelo-tail':200},assembly(),segment)['subtelo-tail']['accession'])
        segment['subtelo-tail']['end']=999
        self.assertIsNone(resolve_sequences({'subtelo-tail':200},assembly(),segment,reference_bound=True)['subtelo-tail']['accession'])

    def test_ambiguous_aliases_are_never_resolved(self):
        data=assembly();data['sequences']['other']={**data['sequences']['NC_000001.11'],'accession':'other'}
        self.assertIsNone(resolve_sequences({'chr1':1000},data,reference_bound=True)['chr1']['accession'])

    def test_ncbi_does_not_substitute_a_newer_assembly(self):
        with self.assertRaises(ValueError):
            retrieve_assembly('GCF_000001405.39',fetch=lambda url:json.dumps({'reports':[{'accession':'GCF_000001405.40'}]}))
        with self.assertRaises(ValueError):retrieve_assembly('human',fetch=lambda url:self.fail('No species lookup'))

    def test_ncbi_pagination_and_optional_cytobands(self):
        calls=[]
        def fetch(url):
            calls.append(url)
            if url.endswith('dataset_report'):return json.dumps({'reports':[{'accession':'GCF_000001405.40','assembly_info':{'assembly_name':'GRCh38.p14'}}]})
            if 'sequence_reports' in url:
                self.assertIn('GCF_000001405.40',url)
                if 'page_token=next' in url:return json.dumps({'reports':[]})
                return json.dumps({'reports':[dict(assembly_accession='GCF_000001405.40',refseq_accession='NC_000001.11',length=1000,chr_name='1')], 'next_page_token':'next'})
            raise OSError('offline cytobands')
        data=retrieve_assembly('GCF_000001405.40',fetch=fetch)
        self.assertEqual(data['sequences']['NC_000001.11']['length'],1000)
        self.assertEqual(len(calls),4)
        self.assertIsNone(data['cytoband_source'])

    def test_local_fasta_offline_and_snapshot_recovery(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ref=root/'custom.fa';ref.write_text('>scaffold-x\nACGTACGT\n')
            settings={'mapping_analysis':{'reference_path':str(ref)}}
            with patch('telotale.storage.reference_metadata.retrieve_assembly',side_effect=AssertionError('No implicit network')):
                data=reference_metadata(settings,root,allow_network=False)
                self.assertEqual(data['sequences']['scaffold-x']['length'],8)
                self.assertFalse(data['assembly'])
                ref.unlink()
                self.assertEqual(reference_metadata(settings,root,allow_network=False),data)

    def test_manifest_checksum_is_required_for_generic_aliases(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ref=root/'custom.fa';ref.write_text('>chr1\n'+'A'*1000+'\n')
            manifest={'assembly_accession':'GCF_000001405.40','reference_sha256':hashlib.sha256(ref.read_bytes()).hexdigest()}
            Path(str(ref)+'.metadata.json').write_text(json.dumps(manifest))
            cache=root/'reports/reference_cache';cache.mkdir(parents=True)
            (cache/'GCF_000001405.40.json').write_text(json.dumps(assembly()))
            settings={'mapping_analysis':{'reference_path':str(ref)}}
            data=reference_metadata(settings,root,allow_network=False)
            self.assertEqual(data['sequences']['chr1']['accession'],'NC_000001.11')
            manifest['reference_sha256']='bad';Path(str(ref)+'.metadata.json').write_text(json.dumps(manifest))
            self.assertIsNone(reference_metadata(settings,root,allow_network=False)['sequences']['chr1']['accession'])

    def test_bam_fallback_reads_header_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'input.bam';header=b'@HD\tVN:1.6\n@SQ\tSN:plasmid-A\tLN:5432\n'
            with gzip.open(path,'wb') as stream:stream.write(b'BAM\x01'+struct.pack('<i',len(header))+header)
            self.assertEqual(bam_dictionary(path),{'plasmid-A':5432})

    def test_nested_workflow_bam_headers_supply_local_scale(self):
        with tempfile.TemporaryDirectory() as tmp:
            run=Path(tmp);root=run/'results';root.mkdir()
            bam=run/'processing/aligned/subtelomeric/barcode01/aligned.bam'
            bam.parent.mkdir(parents=True)
            header=b'@SQ\tSN:Chr04_Tail\tLN:40000\n'
            with gzip.open(bam,'wb') as stream:
                stream.write(b'BAM\x01'+struct.pack('<i',len(header))+header)
            data=reference_metadata({},root,allow_network=False)
            self.assertEqual(data['sequences']['Chr04_Tail']['length'],40000)
            self.assertIsNone(data['sequences']['Chr04_Tail']['accession'])
            self.assertFalse(data['assembly'])

    def test_conflicting_bam_dictionaries_never_establish_a_scale(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);aligned=root/'aligned';aligned.mkdir()
            for i,length in enumerate((100,200)):
                header=f'@SQ\tSN:local\tLN:{length}\n'.encode()
                with gzip.open(aligned/f'{i}.bam','wb') as stream:
                    stream.write(b'BAM\x01'+struct.pack('<i',len(header))+header)
            data=reference_metadata({},root,allow_network=False)
            self.assertNotIn('local',data['sequences'])
            self.assertTrue(data['warnings'])

    def test_read_adapter_preserves_original_alignment_records(self):
        from tests.check_detail_import import read_record
        from telotale.storage.models import Availability as A, Fact
        from telotale.reports.reads.density import read_track_data
        read=read_record(length=1000)
        original={'reference':'scaffold-x','cigar':'10H20S100M5I10D80M785S',
                  'normalized':{'start':500,'end':690},'strand':'-',
                  'query_interval':{'start':100,'end':285,'space':'nanotel_analyzed_read','convention':'zero_based_half_open'}}
        read.alignments=Fact(A.AVAILABLE,[{k:Fact(A.AVAILABLE,v) for k,v in original.items()}])
        self.assertEqual(read_track_data(read)['alignments'],[original])
        self.assertEqual(read.alignments.value[0]['cigar'].value,original['cigar'])

    def test_custom_circular_sequence_requires_matching_local_length(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ref=root/'custom.fa';ref.write_text('>plasmid-A\nACGT\n')
            manifest={'local_sequences':{'plasmid-A':{'length':4,'topology':'circular','role':'plasmid'}}}
            Path(str(ref)+'.metadata.json').write_text(json.dumps(manifest))
            data=reference_metadata({'mapping_analysis':{'reference_path':str(ref)}},root,allow_network=False)
            self.assertEqual(data['sequences']['plasmid-A']['topology'],'circular')
            self.assertFalse(data['assembly'])

    def test_checksum_bound_bundled_metadata_works_offline(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ref=root/'renamed.fa';ref.write_text('>end\nACGT\n>mixed\nAAAA\n')
            bundled=root/'metadata';bundled.mkdir()
            catalog={hashlib.sha256(ref.read_bytes()).hexdigest():{
                'assembly_accession':'GCF_000001405.40',
                'reference_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),
                'segments':{'end':{'accession':'NC_000001.11','start':800,'end':804,'reverse':False}}}}
            (bundled/'references.json').write_text(json.dumps(catalog))
            (bundled/'GCF_000001405.40.json').write_text(json.dumps(assembly()))
            with patch('telotale.storage.reference_metadata.BUNDLED_METADATA',bundled), patch(
                    'telotale.storage.reference_metadata.retrieve_assembly',side_effect=AssertionError('Offline')):
                data=reference_metadata({'mapping_analysis':{'reference_path':str(ref)}},root,allow_network=False)
                self.assertEqual(data['sequences']['end']['offset'],800)
                self.assertEqual(data['sequences']['end']['local_length'],4)
                self.assertIsNone(data['sequences']['mixed']['accession'])
                ref.write_text('>end\nACGA\n>mixed\nAAAA\n')
                changed=reference_metadata({'mapping_analysis':{'reference_path':str(ref)}},root,allow_network=False)
                self.assertIsNone(changed['sequences']['end']['accession'])

    def test_bundled_reference_catalog_is_complete_and_versioned(self):
        bundled=Path(__file__).parents[1]/'src/telotale/resources/reference_metadata'
        catalog=json.loads((bundled/'references.json').read_text())
        self.assertEqual(sorted(len(v['segments']) for v in catalog.values()),[31,48])
        for digest,reference in catalog.items():
            self.assertEqual(digest,reference['reference_sha256'])
            metadata=json.loads((bundled/(reference['assembly_accession']+'.json')).read_text())
            for segment in reference['segments'].values():
                self.assertIn(segment['accession'],metadata['sequences'])
                self.assertGreater(segment['end'],segment['start'])
                self.assertLessEqual(segment['end'],metadata['sequences'][segment['accession']]['length'])

    def test_bundled_references_bind_with_lf_and_crlf_line_endings(self):
        # Git checks the bundled FASTAs out with LF on macOS/Linux and CRLF on
        # Windows; both copies must select the same validated NCBI segments.
        references=Path(__file__).parents[1]/'src/telotale/resources/data/references'
        fastas=sorted(references.glob('*/*.fasta'))
        self.assertEqual(len(fastas),2)
        for fasta in fastas:
            with self.subTest(fasta=fasta.name), tempfile.TemporaryDirectory() as tmp:
                content=fasta.read_bytes().replace(b'\r\n',b'\n')
                bound={}
                for ending in (b'\n',b'\r\n'):
                    copy=Path(tmp)/ending.hex()/fasta.name;copy.parent.mkdir()
                    copy.write_bytes(content.replace(b'\n',ending))
                    with patch('telotale.storage.reference_metadata.retrieve_assembly',side_effect=AssertionError('Offline')):
                        data=reference_metadata({'mapping_analysis':{'reference_path':str(copy)}},None,allow_network=False)
                    self.assertEqual(data['warnings'],[])
                    bound[ending]={name:(s['accession'],s['offset']) for name,s in data['sequences'].items() if s['accession']}
                    self.assertTrue(bound[ending])
                self.assertEqual(bound[b'\n'],bound[b'\r\n'])

    def test_invalid_cached_metadata_preserves_local_lengths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ref=root/'custom.fa';ref.write_text('>local-seq\nAAAA\n')
            cache=root/'reports/reference_cache';cache.mkdir(parents=True)
            (cache/'GCF_000001405.40.json').write_text('[]')
            data=reference_metadata({'mapping_analysis':{'reference_path':str(ref),'assembly_accession':'GCF_000001405.40'}},root,allow_network=False)
            self.assertEqual(data['sequences']['local-seq']['length'],4)
            self.assertTrue(data['warnings'])

    def test_browser_coordinates_links_and_independent_axis(self):
        from tests.check_methylation_viewer import find_node
        # The shared Node locator has no machine-specific fallback.
        command=find_node()
        if not command:self.skipTest('Node.js unavailable')
        script=r"""
const fs=require('fs'),vm=require('vm'),assert=require('assert');
global.window={};vm.runInThisContext(fs.readFileSync(process.argv[1],'utf8'));
window.reportReferenceMetadata={assembly:{accession:'GCF_000001405.40',name:'GRCh38.p14'},sequences:{
  local:{name:'chr1',accession:'NC_000001.11',length:1000,local_length:200,offset:800,reverse:true,
  bands:[{start:0,end:500,name:'p1',arm:'p',stain:'gneg'},{start:500,end:1000,name:'q1',arm:'q',stain:'gpos50'}]}}};
const read={length:1000},alignment={reference:'local',strand:'-',mapq:31,cigar:'100S80M20I10D80M720S',
 normalized:{start:10,end:180,convention:'zero_based_half_open',space:'reference'},query_interval:{start:100,end:280,convention:'zero_based_half_open',space:'nanotel_analyzed_read'},query_strand:'+'};
const source=JSON.stringify(alignment),data={alignments:[alignment,{...alignment,normalized:{start:0,end:1,convention:'zero_based_half_open',space:'reference'},query_strand:'-'}]};
const model=window.reportGenomicMapping(read,data);
assert.equal(model.start,820);assert.equal(model.end,990);assert.equal(model.location,'q1');assert(model.reversed);
assert(model.url.includes('acc=GCF_000001405.40'));assert(model.url.includes('chr=NC_000001.11'));
assert(model.url.includes('from=821'));assert(model.url.includes('to=990'));
const view=window.buildGenomicMapping(model,read,800);assert.deepEqual(view.axes.xaxis3.range,[1000,0]);
assert(view.traces.every(t=>t.xaxis==='x3'));assert.equal(JSON.stringify(alignment),source);
const bandTraces=view.traces.filter(t=>t.meta?.genomicBand);
assert.equal(bandTraces.length,2);
assert.deepEqual(bandTraces.map(t=>[Math.min(...t.x),Math.max(...t.x)]),[[0,500],[500,1000]]);
assert(bandTraces.every(t=>t.y.every(y=>y>=.34-1e-10&&y<=.66+1e-10)));
assert.equal(bandTraces[0].y[0],.5); // rounded end, not a square cap
const cenModel={...model,bands:[{start:0,end:500,name:'p11',arm:'p',stain:'acen'},{start:500,end:1000,name:'q11',arm:'q',stain:'acen'}]};
const cenView=window.buildGenomicMapping(cenModel,read,800);
const centromere=cenView.traces.filter(t=>t.meta?.genomicBand);
assert(centromere.every(t=>t.fillcolor==='#EAB8C7'));
assert(centromere.every(t=>t.x.length>8)); // curved waist, not a triangle
assert.equal(JSON.stringify(alignment),source);

assert(view.annotations.some(a=>a.text.includes('Aligned read span:<br>180')));
assert(view.annotations.some(a=>a.text.includes('Reference span:<br>170')));
assert(view.annotations.some(a=>a.text.includes('100S80M20I10D80M720S')));
assert(window.buildGenomicMapping(window.reportGenomicMapping(read,data,1),read,800).annotations.some(a=>a.text.includes('Marker enlarged')));
const originalLocal=window.reportReferenceMetadata.sequences.local;
window.reportReferenceMetadata.sequences.local={...originalLocal,local_length:1000,offset:0,reverse:false};
const crossing=window.reportGenomicMapping(read,{alignments:[{...alignment,normalized:{...alignment.normalized,start:450,end:550}}]});
assert.equal(crossing.location,'p1\u2013q1');
const unknown=window.reportGenomicMapping(read,{alignments:[{...alignment,normalized:{start:450,end:550}}]});
assert(!unknown.valid);assert.equal(unknown.url,null);
window.reportReferenceMetadata.sequences.local=originalLocal;
window.reportReferenceMetadata={};assert.equal(window.reportGenomicMapping(read,data).url,null);
// Missing or incompatible reference metadata must render a local fallback,
// rather than aborting the entire read view with an undefined interval.
const fallback=window.buildGenomicMapping(window.reportGenomicMapping(read,data),read,800);
assert(fallback.annotations.some(a=>a.text.includes('Local coordinates: 11')));
assert(fallback.annotations.some(a=>a.text.includes('Reference metadata unavailable')));
assert.deepEqual(fallback.axes,{});
assert(window.buildGenomicMapping(unknown,read,800).annotations.some(a=>a.text.includes('Reference coordinate convention unavailable')));
assert(window.buildGenomicMapping(window.reportGenomicMapping(read,{alignments:[]}),read,800).annotations.some(a=>a.text.includes('No mapped alignment exported')));

assert.equal(window.reportGenomicMapping(read,{alignments:[]}).alignment,undefined);
const circular={name:'plasmid-A',length:500,offset:0,topology:'circular',bands:[],accession:null};
window.reportReferenceMetadata={sequences:{local:circular}};
assert.equal(window.reportGenomicMapping(read,data).url,null);
assert(window.buildGenomicMapping(window.reportGenomicMapping(read,data),read,800).annotations.some(a=>a.text.includes('Circular sequence')));
// The exported runtime must decode explicit track data without the browser cache.
vm.runInThisContext(fs.readFileSync(process.argv[2],'utf8'));
const exporter=fs.readFileSync(process.argv[3],'utf8');
const begin=exporter.indexOf('        const readRuntime='),finish=exporter.indexOf('        const runtime=',begin);
assert(begin>=0&&finish>begin);
const portable=vm.runInNewContext(exporter.slice(begin,finish)+';genomicRuntime+readRuntime+readLoader;', {window,JSON});
const standalone={window:{},URLSearchParams};vm.runInNewContext(portable,standalone);
assert.equal(typeof standalone.window.renderReadTracks,'function');
assert.equal(typeof standalone.window.buildGenomicMapping,'function');
const packed={_track_payload_version:1,_track_arrays:[[[0,100,1]]],density:{exact:{$track_array:0}}};
assert.equal(JSON.stringify(standalone.window.reportReadTracks({track_data:packed})),JSON.stringify({density:{exact:[[0,100,1]]}}));
// Exercise the actual card branch without requiring a synthetic browser DOM.
const browser=fs.readFileSync(process.argv[4],'utf8');
const cardStart=browser.indexOf('    // Keep separate assignments separate'),cardEnd=browser.indexOf('    const statusText=',cardStart);
assert(cardStart>=0&&cardEnd>cardStart);
const cardBranch=browser.slice(cardStart,cardEnd);
function cards(chromosomes,enabled){const result=[];vm.runInNewContext(cardBranch,{read:{chromosomes},source:{page:{dataset:{mappingEnabled:enabled}}},summaryCard:(...args)=>result.push(args)});return result;}
assert.equal(cards([], 'true')[0][0],'Mapping');assert.equal(cards([], 'true')[0][1],'No mapping');
assert.equal(cards(['chr11q'], 'true')[0][1],'chr11q');
assert.equal(cards([], 'false').length,0);assert.equal(cards([], undefined).length,0);
// Both boundary meanings are shown by the actual line traces in the legend.
const densitySource=fs.readFileSync(process.argv[2],'utf8');
const boundaryStart=densitySource.indexOf('  const called = inclusive || mismatch || exact;');
const boundaryEnd=densitySource.indexOf('  // Compact shared lanes',boundaryStart);
const boundaryTraces=[],boundaryAnnotations=[],boundaryShapes=[];
vm.runInNewContext(densitySource.slice(boundaryStart,boundaryEnd),{
 window:{reportSingleReadStyle:{semantic:role=>role==='boundary'?'#343A40':'#8050B0'}},
 read:{length:1000},exact:[0,400],mismatch:null,inclusive:[0,600],
 options:{tsqEnabled:true,ordinaryTvrEnabled:false},
 traces:boundaryTraces,annotations:boundaryAnnotations,shapes:boundaryShapes});
assert.equal(boundaryAnnotations.length,0);assert.equal(boundaryShapes.length,0);
assert(boundaryTraces.some(t=>t.legendgroup==='called-boundary'&&t.name.includes('including TSQ')&&t.name.includes('0.600 kb')&&t.line.dash==='dash'));
assert(boundaryTraces.some(t=>t.legendgroup==='canonical-boundary'&&t.name.includes('0.400 kb')&&t.line.dash==='dot'));
console.log('Genomic mapping and standalone export JavaScript assertions passed');
"""
        asset=Path(__file__).parents[1]/'src/telotale/reports/assets/genomic_mapping.js'
        process=subprocess.run([command,'-e',script,str(asset),str(asset.with_name('read_density.js')),str(asset.with_name('graph_export.js')),str(asset.with_name('read_browser.js'))],capture_output=True,text=True,timeout=30)
        self.assertEqual(process.returncode,0,process.stderr)


if __name__=='__main__':unittest.main()
