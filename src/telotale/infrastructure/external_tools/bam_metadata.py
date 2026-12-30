"""Read-only, cancellable BAM integrity/header/count inspection."""
import json
import re
from pathlib import Path
from telotale.contracts.alignment import BamMetadata
from telotale.infrastructure.external_tools.shell import format_command


def _lines(result):
    if getattr(result, 'stdout_truncated', False) is True:
        with result.stdout_log_path.open(encoding=result.output_encoding) as stream:
            yield from stream
    else:
        yield from result.stdout.splitlines()


def inspect_alignment_bam(path, barcode, executor):
    """Scan counts once with flagstat; preserve secondary records and MM/ML.

    QC-pass/fail primary reads both contribute. Secondary/supplementary records
    never inflate the mapping-state classification. No index or source write is
    required. Header comments may be large: consume complete bounded-capture
    logs, retaining only dictionary/sort metadata needed by existing validators.
    """
    path = Path(path)
    before = path.stat()
    signature = (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
    executor.check_cancelled()
    executor.execute(format_command(['samtools', 'quickcheck', '-u', '-v', path]), capture_output=True)
    header_result = executor.execute(format_command(['samtools', 'view', '-H', path]), capture_output=True)
    header, order = [], 'unknown'
    for line in _lines(header_result):
        executor.check_cancelled()
        line = line.rstrip('\r\n')
        if line.startswith('@SQ\t'):
            header.append(line)
        elif line.startswith('@HD\t'):
            order = next((part[3:] for part in line.split('\t') if part.startswith('SO:')), 'unknown')
    result = executor.execute(format_command(['samtools', 'flagstat', '-O', 'json', path]), capture_output=True)
    counts = json.loads(''.join(_lines(result)))
    try:
        groups = [counts['QC-passed reads'], counts['QC-failed reads']]
        total = sum(group['primary'] for group in groups)
        mapped = sum(group['primary mapped'] for group in groups)
        mapped_records = sum(group['mapped'] for group in groups)
        if (type(total) is not int or type(mapped) is not int or not 0 <= mapped <= total
                or type(mapped_records) is not int or mapped_records < mapped):
            raise ValueError('Invalid primary counts')
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError('Cannot determine primary mapping counts for ' + str(path)
                         + '; use samtools with primary/primary mapped flagstat JSON support.') from error
    after = path.stat()
    if signature != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns):
        raise ValueError(f'BAM changed during inspection: {path}')
    return BamMetadata(path, barcode, mapped, total-mapped, order, tuple(header), signature, mapped_records)


def cigar_query_interval(cigar: str, reverse: bool = False) -> tuple[int, int, int] | None:
    """Return the aligned half-open span and full original read length from SAM CIGAR.

    Hard and soft clips contribute original-read offsets and length. Insertions
    consume query bases; deletions and skipped reference bases do not. Reverse
    alignments are mirrored from reference-facing CIGAR onto the original read.
    Return None for missing, malformed or internally clipped alignments. The
    caller must verify this full length against its analyzed sequence before
    applying the coordinates to that sequence.
    """
    if not isinstance(cigar, str) or not re.fullmatch(r'(?:[1-9]\d*[MIDNSHP=X])+', cigar):
        return None
    ops = [(int(n), op) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar)]
    core = [i for i, (_, op) in enumerate(ops) if op not in {'S', 'H'}]
    if not core or any(op in {'S', 'H'} for _, op in ops[core[0]:core[-1]+1]):
        return None
    leading = sum(n for n, _ in ops[:core[0]])
    aligned = sum(n for n, op in ops[core[0]:core[-1]+1] if op in {'M', 'I', '=', 'X'})
    length = sum(n for n, op in ops if op in {'M', 'I', 'S', 'H', '=', 'X'})
    if not aligned:
        return None
    start, end = leading, leading + aligned
    if reverse:
        start, end = length-end, length-start
    return start, end, length
