"""Stream original-orientation read sequences from BAM without a FASTQ copy.

Samtools decodes BAM into a pipe. NanoTel consumes QNAME/SEQ only; mapping and
methylation continue to use the untouched source BAM, including all its tags.
Secondary and supplementary alignments are excluded, while unmapped reads are
retained. Records are not deduplicated by QNAME: independent primary records
must not be silently collapsed.
"""
from collections import deque
import shutil
import subprocess
import sys
from threading import Thread


_COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN=', 'TGCAYRSWMKVHDBN=')


def iter_bam_records(path):
    """Yield single-end primary reads in file order and their sequenced strand.

    BAM stores reverse alignments reverse-complemented. Undo that storage
    transformation before NanoTel applies its existing sequence analysis.
    """
    samtools = shutil.which('samtools')
    if not samtools:
        raise RuntimeError('Direct BAM input requires samtools on PATH.')
    messages = deque(maxlen=20)
    process = subprocess.Popen(
        [samtools, 'view', '-F', '2304', str(path)], stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, text=True, encoding='ascii', errors='replace')

    def collect_errors():
        for line in process.stderr:
            messages.append(line.rstrip())

    reader = Thread(target=collect_errors, daemon=True)
    reader.start()
    skipped = 0
    try:
        for line in process.stdout:
            fields = line.rstrip('\r\n').split('\t', 11)
            if len(fields) < 11:
                raise ValueError(f'Invalid SAM record while reading BAM: {path}')
            name, flag, sequence = fields[0], int(fields[1]), fields[9]
            if flag & 0x900:  # Defensive if a replacement Samtools ignores -F.
                continue
            if flag & 1:
                raise ValueError('NanoTel direct BAM input requires single-end reads; use FASTQ for paired-end input.')
            if sequence == '*':
                skipped += 1
                continue
            sequence = sequence.upper()
            if flag & 16:
                sequence = sequence.translate(_COMPLEMENT)[::-1]
            yield name, sequence
        status = process.wait()
        reader.join()
        if status:
            raise RuntimeError(f'Could not read BAM {path}: ' + '\n'.join(messages))
        if skipped:
            print(f'WARNING: {path}: skipped {skipped} primary records without a sequence.', file=sys.stderr)
    finally:
        process.stdout.close()
        if process.poll() is None:
            process.terminate()
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
        reader.join(timeout=5)
        process.stderr.close()
