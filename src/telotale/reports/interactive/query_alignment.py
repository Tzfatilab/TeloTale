"""Convert exported or verifiable CIGAR query spans to NanoTel's analyzed orientation."""
from telotale.infrastructure.external_tools.bam_metadata import cigar_query_interval
from telotale.reports.interactive.coordinates import integer
from telotale.storage.models import Availability as A, Fact, unavailable


def query_alignment(row, read_length, reversed_read, evidence):
    """Query interval and strand Facts expressed on the NanoTel analyzed-read axis.

    Missing exports may be recovered from CIGAR when full read length and
    analyzed orientation are explicit. Invalid explicit coordinates are never
    replaced by inferred values. No trimming offsets are guessed.

    Args:
        row: Source row or output row values.
        read_length: Read-length value in base pairs.
        reversed_read: Whether NanoTel analyzed the reverse complement of the read.
        evidence: Source references supporting the returned measurement.

    Returns:
        Query interval and strand Facts expressed on the NanoTel analyzed-read axis.
    """
    missing = unavailable('Aligned query coordinates were not exported in a supported coordinate system')
    result = {'query_interval': missing, 'query_strand': missing}
    coordinates = ('alignment_query_start', 'alignment_query_end', 'alignment_query_length')
    absent = all(row.get(key) in (None, '') for key in coordinates)
    if absent:
        # Older tables may retain only CIGAR. Recover the original-read axis
        # only when its full length and NanoTel orientation can be verified.
        if (row.get('alignment_query_convention') not in (None, '', 'zero_based_half_open')
                or row.get('alignment_query_space') not in (None, '', 'original_read')
                or row.get('alignment_direction') not in {'+', '-'}):
            return result
        recovered = cigar_query_interval(row.get('alignment_cigar'), row['alignment_direction'] == '-')
        if recovered is None:
            return result
        start, end, length = recovered
    else:
        if (row.get('alignment_query_convention') != 'zero_based_half_open'
                or row.get('alignment_query_space') != 'original_read'):
            return result
        try:
            start, end, length = (integer(row.get(key)) for key in coordinates)
        except (ValueError, TypeError, OverflowError):
            return {key: unavailable('Invalid exported query coordinates', A.INVALID) for key in result}
    if length != read_length:
        missing = unavailable('Full original read length (including hard clips) differs from the analyzed sequence; trimming or omitted bases prevent a reliable read interval', A.MISSING if absent else A.INVALID)
        return {'query_interval': missing, 'query_strand': missing}
    if type(reversed_read) is not bool:
        missing = unavailable('NanoTel analyzed-read orientation was not exported')
        return {'query_interval': missing, 'query_strand': missing}
    try:
        strand = row.get('alignment_direction')
        if length != read_length or not 0 <= start < end <= length or strand not in {'+', '-'}:
            raise ValueError('Query coordinates or length disagree with the analyzed read')
        if reversed_read:
            # Mirror both half-open endpoints and strand onto NanoTel's axis.
            start, end = length-end, length-start
            strand = '+' if strand == '-' else '-'
        result['query_interval'] = Fact(A.AVAILABLE, dict(start=start, end=end,
            convention='zero_based_half_open', space='nanotel_analyzed_read'),
            unit='bp', origin='presentation_aggregate', evidence=evidence)
        result['query_strand'] = Fact(A.AVAILABLE, strand, evidence=evidence,
                                      origin='presentation_aggregate')
    except (ValueError, TypeError, OverflowError):
        result = {key: unavailable('Invalid exported query coordinates', A.INVALID) for key in result}
    return result
