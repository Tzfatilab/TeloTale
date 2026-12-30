"""Run real explicit unmapped-BAM alignment and Modkit smoke checks. Invoke this file explicitly.

Requires samtools, minimap2 and modkit on PATH. Synthetic fixtures are temporary;
both explicit alignment entry points must preserve MM/ML/MN, strands and expected methylation.
"""
from pathlib import Path
import hashlib
import json
import random
import subprocess
import shutil
import tempfile
import sys
from types import SimpleNamespace
from unittest.mock import Mock

ROOT=Path(__file__).resolve().parents[1]
from telotale.workflow.stages.aligner import AlignmentProcessor
from telotale.infrastructure.external_tools.commands import CommandExecutor
from telotale.analysis.post_analysis.mapping import run_modkit_pileup


def main():
    missing = [name for name in ('samtools','minimap2','modkit') if not shutil.which(name)]
    if missing:
        raise SystemExit('Missing tools: ' + ', '.join(missing))
    with tempfile.TemporaryDirectory(prefix='telotale-mod-bam-') as directory:
        work=Path(directory)/'real tools with spaces'
        work.mkdir()
        inputs=work/'input/barcode05'
        inputs.mkdir(parents=True,exist_ok=True)
        rng=random.Random(57)
        head=''.join(rng.choices('ACGT',k=6000))
        tail=''.join(rng.choices('ACGT',k=6000))
        reference=work/'selected reference.fasta'
        reference.write_text('>chr1_Head\n'+head+'\n>chr1_Tail\n'+tail+'\n')
        template=head[400:2400]
        reverse=template.translate(str.maketrans('ACGT','TGCA'))[::-1]
        sam=work/'source.sam'
        with sam.open('w') as stream:
            stream.write('@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:wrong_reference\tLN:6000\n')
            for number,seq in enumerate([template,template,reverse,reverse],1):
                count=seq.count('C')
                mm='C+m,'+','.join(['0']*count)+';'
                ml='C,'+','.join(['255']*count)
                row=[f'read{number}','4','*','0','0','*','*','0','0',seq,'I'*len(seq),
                     'MM:Z:'+mm,'ML:B:'+ml,'MN:i:'+str(len(seq))]
                stream.write('\t'.join(row)+'\n')
        source=inputs/'source.bam'
        subprocess.run(['samtools','view','-b','-o',str(source),str(sam)],check=True)
        original=hashlib.sha256(source.read_bytes()).hexdigest()
        logger=Mock()
        executor=CommandExecutor(logger)
        output=work/'aligned'
        output.mkdir(exist_ok=True)
        context=SimpleNamespace(logger=logger,command_executor=executor,
            config_manager=SimpleNamespace(get_reference_path=lambda org:str(reference),get_alignment_params=lambda:{}),
            path_manager=SimpleNamespace(get_aligned_dir_path=lambda:output),validate_tools=executor.check_tool_available)
        context.validate_tools=lambda names:all(executor.check_tool_available(name) for name in names)
        processor=AlignmentProcessor(context)
        result=processor.execute(str(inputs.parent),'human',input_type='bam',
                                 use_existing_alignment=True,verify_reference=True)
        assert result.success,result.error
        aligned=output/'aligned_barcode05_1.bam'
        rows=[line.split('\t') for line in subprocess.check_output(['samtools','view',str(aligned)],text=True).splitlines()]
        primary=[r for r in rows if not int(r[1]) & (4|256|2048)]
        assert len(primary)==4,len(primary)
        assert {bool(int(r[1])&16) for r in primary}=={False,True}
        assert all(any(f.startswith('MM:Z:') for f in r[11:]) for r in primary)
        assert all(any(f.startswith('ML:B:') for f in r[11:]) for r in primary)
        assert all('MN:i:2000' in r[11:] for r in primary)
        new_output=work/'aligned unmapped input'
        context.path_manager.get_aligned_dir_path=lambda:new_output
        fresh=AlignmentProcessor(context)
        result=fresh.execute(str(inputs.parent),'human',input_type='bam',verify_reference=True)
        assert result.success,result.error
        fresh_rows=[line.split('\t') for line in subprocess.check_output(['samtools','view',str(new_output/aligned.name)],text=True).splitlines()]
        assert sorted(rows)==sorted(fresh_rows),'Fresh and remapped BAM records differ'
        bed=work/'methylation.bed'
        run_modkit_pileup(aligned,bed,.75,.75,.75,120,reference_path=reference)
        sites=[line.split('\t') for line in bed.read_text().splitlines() if line and not line.startswith('#')]
        assert sites,'No methylation sites emitted'
        assert all(float(row[10])==100 for row in sites),{row[10] for row in sites}
        # Reuse external alignments even when the selected reference is absent.
        # No FASTA is supplied to pileup; modification calls must stay identical.
        reused_output=work/'reused external mapping'
        context.path_manager.get_aligned_dir_path=lambda:reused_output
        context.config_manager.get_reference_path=lambda org:str(work/'absent.fasta')
        external=AlignmentProcessor(context)
        before=aligned.read_bytes()
        plan=external.plan_input(aligned,'human',methylation_required=True)
        assert not plan.reference_verified
        result=external.execute(str(aligned),'human',alignment_plan=plan)
        assert result.success,result.error
        assert aligned.read_bytes()==before
        reused=next(reused_output.glob('*.bam'))
        assert reused.read_bytes()==before
        local_bed=work/'external methylation.bed'
        run_modkit_pileup(reused,local_bed,.75,.75,.75,120,reference_path=None)
        local_sites=[line.split('\t') for line in local_bed.read_text().splitlines()
                     if line and not line.startswith('#')]
        assert sorted(local_sites)==sorted(sites),'Reference-free pileup changed modification calls'

        assert {row[5] for row in sites}=={'+','-'},{row[5] for row in sites}
        assert hashlib.sha256(source.read_bytes()).hexdigest()==original
        summary=dict(primary_alignments=len(primary),forward=sum(not int(r[1])&16 for r in primary),
                     reverse=sum(bool(int(r[1])&16) for r in primary),methylation_rows=len(sites),
                     methylation_percent=100,original_bam_unchanged=True,
                     verified_explicit_unmapped_routes=True)
        (work/'verification.json').write_text(json.dumps(summary,indent=2))
        print('REAL TOOLS PASS: '+json.dumps(summary),flush=True)


if __name__ == '__main__':
    main()
