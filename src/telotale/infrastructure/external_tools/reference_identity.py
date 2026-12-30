"""Compare a selected FASTA with the reference dictionary recorded in a BAM.

Names and lengths protect coordinate compatibility. Attaching a selected FASTA
to external BAM coordinates also requires per-contig M5 checksums: identical
lengths do not prove that the underlying reference sequences are identical.
BAM reuse itself does not require an accompanying FASTA.
"""
import gzip
import hashlib
from pathlib import Path


def fasta_dictionary(reference, check_cancelled=None):
    """Read lengths and SAM M5 checksums without modifying the selected FASTA."""
    reference = Path(reference).expanduser()
    opener = gzip.open if reference.name.lower().endswith('.gz') else open
    sequences = {}
    name, length, digest = None, 0, None

    def finish():
        if name is not None:
            if length == 0 or name in sequences:
                raise ValueError(f'Empty or duplicate reference contig: {name}')
            sequences[name] = (length, digest.hexdigest())

    with opener(reference, 'rb') as stream:
        for number, line in enumerate(stream):
            if check_cancelled is not None and number % 5000 == 0:
                check_cancelled()
            if line.startswith(b'>'):
                finish()
                tokens = line[1:].split()
                if not tokens:
                    raise ValueError('Reference FASTA has an empty contig name')
                name = tokens[0].decode('utf-8')
                length, digest = 0, hashlib.md5()
            else:
                bases = b''.join(line.split()).upper()
                if bases and name is None:
                    raise ValueError('Expected a FASTA reference, not an alignment index')
                if bases:
                    length += len(bases)
                    digest.update(bases)
    finish()
    if not sequences:
        raise ValueError('Reference FASTA contains no sequences')
    return sequences


def header_matches_reference(header, sequences, *, require_digest=True):
    """Require the same dictionary from a header string or streamed header lines."""
    found = {}
    lines = header.splitlines() if isinstance(header, str) else header
    for line in lines:
        line = line.rstrip('\r\n')
        if not line.startswith('@SQ\t'):
            continue
        fields = {}
        for field in line.split('\t')[1:]:
            tag, separator, value = field.partition(':')
            if not separator or tag in fields:
                return False
            fields[tag] = value
        name = fields.get('SN')
        if name not in sequences or name in found:
            return False
        try:
            length = int(fields.get('LN', ''))
        except ValueError:
            return False
        expected_length, expected_digest = sequences[name]
        digest = fields.get('M5', '').lower()
        if length != expected_length or (require_digest and not digest):
            return False
        if digest and digest != expected_digest:
            return False
        found[name] = length
    return found.keys() == sequences.keys()
