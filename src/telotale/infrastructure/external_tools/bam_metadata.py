"""Read-only, cancellable BAM integrity/header/count inspection."""
import json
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
