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
    def test_unverified_reference_never_uses_selected_fasta_or_stale_ncbi_snapshot(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)/'results'
            (root/'reports').mkdir(parents=True)
            reference=Path(folder)/'unrelated.fasta'
            reference.write_text('>chr1\n'+'A'*1000+'\n')
            (root/'reports/reference_metadata.json').write_text(json.dumps({
                'reference_path':None,'assembly':assembly(),'sequences':{'chr1':{'accession':'NC_000001.11'}}}))
            bam=Path(folder)/'processing/aligned/source.bam'
            bam.parent.mkdir(parents=True)
            header=b'@SQ\tSN:custom_scaffold\tLN:777\n'
            with gzip.open(bam,'wb') as stream:
                stream.write(b'BAM\x01'+struct.pack('<i',len(header))+header)
            with patch('telotale.storage.reference_metadata.local_dictionary',side_effect=AssertionError('Unrelated FASTA')):
                result=reference_metadata({'mapping_analysis':{'reference_verified':False,
                    'reference_path':str(reference),'assembly_accession':'GCF_000001405.40'}},root,allow_network=False)
            self.assertEqual(result['assembly'],{})
            self.assertEqual(set(result['sequences']),{'custom_scaffold'})
            self.assertEqual(result['sequences']['custom_scaffold']['length'],777)
            self.assertIsNone(result['sequences']['custom_scaffold']['accession'])
            self.assertTrue(any('unverified' in w for w in result['warnings']))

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

assert(view.annotations.some(a=>a.text.includes('180 bp of 1.00 kb (18.0%)')));
assert(view.annotations.some(a=>a.text==='<b>170 bp</b>'));
assert(view.annotations.some(a=>a.hovertext?.includes('100S80M20I10D80M720S')));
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
assert(fallback.annotations.some(a=>a.text.includes('11\u2013180')));
assert(fallback.annotations.some(a=>a.text==='<b>Local reference</b>'));
assert.equal(fallback.traces.length,1);assert.equal(fallback.traces[0].fill,undefined);
assert.deepEqual(fallback.axes.xaxis3.range,[10,180]);
assert(window.buildGenomicMapping(unknown,read,800).annotations.some(a=>a.text.includes('Reference coordinate convention unavailable')));
assert(window.buildGenomicMapping(window.reportGenomicMapping(read,{alignments:[]}),read,800).annotations.some(a=>a.text.includes('No alignment available for this read.')));

assert.equal(window.reportGenomicMapping(read,{alignments:[]}).alignment,undefined);
const circular={name:'plasmid-A',length:500,offset:0,topology:'circular',bands:[],accession:null};
window.reportReferenceMetadata={sequences:{local:circular}};
assert.equal(window.reportGenomicMapping(read,data).url,null);
assert(window.buildGenomicMapping(window.reportGenomicMapping(read,data),read,800).annotations.some(a=>a.text.includes('Circular sequence')));
// Local intervals never pretend to represent a whole chromosome.
const compactModel=window.reportGenomicMapping(read,data);
const compact=window.buildGenomicMapping(compactModel,read,800);
assert.deepEqual(compact.axes.xaxis3.range,[10,180]);
assert(compact.annotations.some(a=>a.text.includes('<b>local</b>')));
assert(compact.annotations.some(a=>a.text==='<b>170 bp</b>'));
assert(compact.annotations.some(a=>a.text.includes('180 bp of 1.00 kb (18.0%)')));
assert.equal(compact.traces.length,1);assert.equal(compact.traces[0].line.width,2);
assert.equal(compactModel.ideogram,false);
const unknownQuery=window.reportGenomicMapping(read,{alignments:[{...alignment,query_interval:null,query_interval_reason:'Hard clips differ from analyzed sequence'}]});
const unavailableView=window.buildGenomicMapping(unknownQuery,read,800);
assert(unavailableView.annotations.some(a=>a.text.includes('Unavailable')&&a.hovertext?.includes('Hard clips')));
assert.equal(unavailableView.traces.length,1);
assert.equal(window.genomicConnector({},unknownQuery).length,0);
const empty=window.buildGenomicMapping(window.reportGenomicMapping(read,{alignments:[]}),read,800);
assert.equal(empty.traces.length,0);assert.deepEqual(empty.axes,{});
assert.equal(empty.annotations.length,2);assert.equal(empty.shapes.length,1);
window.reportReferenceMetadata={assembly:{accession:'GCF_000001405.40',name:'GRCh38'},sequences:{local:{...circular,accession:'NC_000001.11'}}};
const ncbiNoBands=window.reportGenomicMapping(read,data);
assert(ncbiNoBands.url);assert(!ncbiNoBands.ideogram);
assert(window.buildGenomicMapping(ncbiNoBands,read,800).annotations.some(a=>a.text==='<b>NC_000001.11</b>'));
// Both reference modes use the same four-column metadata hierarchy.
for(const figure of [view,compact]) {
  for(const label of ['Mapped read bases','Strand','MAPQ','CIGAR','Coordinates','Reference span'])
    assert(figure.annotations.some(a=>a.text===label));
  assert.equal(figure.shapes.filter(s=>s.name==='mapping-text-separator').length,3);
  assert(figure.annotations.every(a=>a.bgcolor===undefined));
  assert(figure.copyPosition.x>0&&figure.copyPosition.y>0);
  const labels=figure.annotations.filter(a=>['Mapped read bases','Strand','MAPQ','CIGAR'].includes(a.text));
  assert(labels.every(a=>a.y===labels[0].y));
}
assert(view.annotations.some(a=>a.text.includes('Reverse (\u2212)'.replace('\\u2212','\u2212'))||a.text.includes('Reverse')));
assert(view.annotations.some(a=>a.text.includes('Reference locus')&&a.text.includes('1q1')));
assert(view.annotations.some(a=>a.text==='Assembly ID'));
assert(!compact.annotations.some(a=>a.text==='Assembly ID'||a.text.includes('View region in NCBI')));
const longName='custom_scaffold_'+('x'.repeat(200));
const longCigar='1M1I'.repeat(100);
const longModel=window.reportGenomicMapping(read,{alignments:[{...alignment,reference:longName,cigar:longCigar}]});
const longView=window.buildGenomicMapping(longModel,read,800,0,1,850);
assert(longView.annotations.some(a=>a.hovertext===longCigar&&a.text.length<80));
assert(longView.annotations.some(a=>a.hovertext?.includes(longName)&&a.text.includes('\u2026')));
assert.deepEqual(longView.axes.xaxis3.range,[10,180]);
assert.equal(JSON.stringify(alignment),source);
// Connector endpoints respect both query strand and reference binding orientation.
const axis=(range,offset,length)=>({range,_offset:offset,l2p:v=>(v-range[0])/(range[1]-range[0])*length});
const layout={_size:{l:0,t:0,w:1000,h:800},xaxis2:axis([0,1],0,1000),
 yaxis2:axis([0,2],0,100),xaxis3:axis([10,180],30,600),yaxis3:axis([0,1],500,30)};
const forward=window.genomicConnector(layout,compactModel);assert.equal(forward.length,1);
const reverse=window.genomicConnector(layout,{...compactModel,alignment:{...compactModel.alignment,query_strand:'-'}});
assert.notEqual(forward[0].path,reverse[0].path);
assert.equal(window.genomicConnector({...layout,xaxis2:axis([.5,1],0,1000)},compactModel).length,0);
assert.notEqual(window.genomicConnector({...layout,_size:{...layout._size,w:1500}},compactModel)[0].path,forward[0].path);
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
assert(boundaryTraces.some(t=>t.legendgroup==='canonical-boundary'&&t.name.includes('0.400 kb')&&t.line.dash==='solid'));
const canonicalBoundary=boundaryTraces.find(t=>t.legendgroup==='canonical-boundary');
const calledBoundary=boundaryTraces.find(t=>t.legendgroup==='called-boundary');
assert.deepEqual(Array.from(canonicalBoundary.x),[.4,.4]);
assert.deepEqual(Array.from(calledBoundary.x),[.6,.6]);
assert.equal(canonicalBoundary.marker.symbol,'diamond');assert.equal(calledBoundary.marker.symbol,'triangle-down');
assert(canonicalBoundary.line.width>=3);
assert(calledBoundary.y[1]>canonicalBoundary.y[1]&&canonicalBoundary.y[1]>1);
console.log('Genomic mapping and standalone export JavaScript assertions passed');
"""
        asset=Path(__file__).parents[1]/'src/telotale/reports/assets/genomic_mapping.js'
        process=subprocess.run([command,'-e',script,str(asset),str(asset.with_name('read_density.js')),str(asset.with_name('graph_export.js')),str(asset.with_name('read_browser.js'))],capture_output=True,text=True,timeout=30)
        self.assertEqual(process.returncode,0,process.stderr)


class QueryCoordinateChecks(unittest.TestCase):
    def recover(self, cigar='3400H146S5000M30I100D4000M47184S', length=59760,
                strand='+', reversed_read=False, **values):
        from telotale.reports.interactive.query_alignment import query_alignment
        return query_alignment(dict(alignment_cigar=cigar, alignment_direction=strand, **values),
                               length, reversed_read, [])

    def test_clips_insertions_deletions_and_supplementary_original_axis(self):
        from telotale.infrastructure.external_tools.bam_metadata import cigar_query_interval
        from telotale.workflow.stages.aligner import AlignmentProcessor
        cigar='3400H146S5000M30I100D4000M47184S'
        self.assertEqual(cigar_query_interval(cigar), (3546,12576,59760))
        self.assertEqual(AlignmentProcessor._cigar_query_interval(cigar), (3546,12576,59760))
        facts=self.recover()
        self.assertEqual(facts['query_interval'].value['start'],3546)
        self.assertEqual(facts['query_interval'].value['end'],12576)
        self.assertNotEqual(12576-3546,9100)  # reference and query spans differ
        for strand,reverse,start,end,query_strand in [('+',False,3546,12576,'+'),
                ('-',False,47184,56214,'-'),('+',True,47184,56214,'-'),
                ('-',True,3546,12576,'+')]:
            with self.subTest(strand=strand,reverse=reverse):
                f=self.recover(strand=strand,reversed_read=reverse)
                self.assertEqual((f['query_interval'].value['start'],f['query_interval'].value['end']), (start,end))
                self.assertEqual(f['query_strand'].value,query_strand)

    def test_unknown_orientation_and_clipped_sequence_never_guess(self):
        self.assertIn('orientation',self.recover(reversed_read=None)['query_interval'].reason)
        self.assertIn('hard clips',self.recover(length=56360)['query_interval'].reason)
        for cigar in ('*','10M2S10M','10S','0M'):
            with self.subTest(cigar=cigar):
                self.assertNotEqual(self.recover(cigar=cigar)['query_interval'].status,'available')

    def test_csv_and_retained_workbook_recover_identical_query_intervals(self):
        from dataclasses import asdict
        import csv
        from tests.check_detail_import import read_record
        from telotale.reports.interactive.importers import ResultImporter
        from telotale.reports.reads.density import read_track_data
        from telotale.storage.models import Availability as A, Barcode, Evidence, Fact
        cigar='3400H146S5000M30I100D4000M47184S'
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            (root/'barcode01_analysis.json').write_text(json.dumps({
                'barcode':'barcode01','analyzed_read_reverse_complemented':False}))
            path=root/'barcode01_combined.csv'
            row=dict(read_id='read-1',alignment_genome='scaffold_Head',alignment_direction='+',
                     alignment_cigar=cigar,alignment_mapq=60,alignment_genome_start=101,
                     alignment_genome_end=9200,alignment_coordinate_convention='one_based_inclusive')
            with path.open('w',newline='') as stream:
                writer=csv.DictWriter(stream,fieldnames=list(row));writer.writeheader();writer.writerow(row)
            importer=ResultImporter(root)
            try:
                importer.mapping_paths=[path]
                original=read_record(length=59760)
                barcode=Barcode('barcode','barcode01',reads=[original])
                importer.mapping(barcode)
                exported=read_track_data(original)['alignments'][0]
                self.assertEqual(exported['query_interval']['start'],3546)
                self.assertEqual(exported['query_interval']['end'],12576)
                records=original.alignments.value
                # A retained workbook may predate query-coordinate columns.
                for record in records:
                    record.pop('query_interval');record.pop('query_strand')
                ev=Evidence('saved-workbook')
                importer.mapping_paths=[]
                importer.saved_statistics['Read mappings']=(None,[(dict(barcode='barcode01',read_id='1',
                    Part=1,Value=json.dumps(asdict(Fact(A.AVAILABLE,records)))),ev)])
                restored=read_record(length=59760)
                importer.mapping(Barcode('barcode','barcode01',reads=[restored]))
                self.assertEqual(read_track_data(restored)['alignments'][0]['query_interval'],exported['query_interval'])
                self.assertEqual(restored.alignments.value[0]['cigar'].value,cigar)
            finally:
                importer.close()

    def test_explicit_exports_remain_authoritative(self):
        values=dict(alignment_query_start=20,alignment_query_end=40,alignment_query_length=59760,
                    alignment_query_space='original_read',alignment_query_convention='zero_based_half_open')
        self.assertEqual(self.recover(**values)['query_interval'].value['start'],20)
        values['alignment_query_end']=10
        self.assertEqual(self.recover(**values)['query_interval'].status,'invalid')
        self.assertNotEqual(self.recover(alignment_query_space='trimmed_read')['query_interval'].status,'available')
        self.assertNotEqual(self.recover(alignment_query_start=20)['query_interval'].status,'available')


if __name__=='__main__':unittest.main()
