"""Join exported source records by NanoTel Serial while preserving original IDs."""

from functools import lru_cache
from telotale.storage.models import Availability as A, Fact


def assign_display_numbers(barcode):
    """Number the complete detected population in source order, before filtering."""
    def order(read):
        source = read.metrics.get('read_number')
        serial = serial_number(source.value) if source and source.status == A.AVAILABLE else None
        return (serial is None, serial or 0, read.original_id, read.id)

    for number, read in enumerate(sorted(barcode.reads, key=order), 1):
        read.metrics['display_label'] = Fact(A.AVAILABLE, f'Read {number}',
            origin='presentation_aggregate', evidence=read.evidence.copy())


def read_label(read):
    """Use the report number for display; preserve NanoTel Serial for source joins."""
    display = read.metrics.get('display_label')
    if display and display.status == A.AVAILABLE:
        return display.value
    return read.original_id.split()[0]


def serial_number(value):
    try:
        number = float(value)
        return int(number) if number >= 1 and number.is_integer() else None
    except (TypeError, ValueError, OverflowError):
        return None


class ReadIndex:
    def __init__(self, reads):
        self.full, self.tokens, self.serials = {}, {}, {}
        for read in reads:
            self.full.setdefault(read.original_id, []).append(read)
            self.tokens.setdefault(read.original_id.split()[0], []).append(read)
            fact = read.metrics.get('read_number')
            if fact and fact.status == 'available':
                self.serials.setdefault(serial_number(fact.value), []).append(read)

        # Repeated window/hit rows share identities. Cache only this index's
        # immutable resolution, with a bounded size and fresh caller-owned lists.
        self._cached_find = lru_cache(maxsize=4096)(self._find)
        self._last_unique_key = None
        self._last_unique_read = None

    def find(self, identifier, serial=None):
        identifier = str(identifier or '').strip()
        if not identifier:
            return []
        return list(self._cached_find(identifier, serial_number(serial)))

    def find_unique(self, identifier, serial=None):
        """Resolve adjacent detail rows once, preserving ambiguous/missing joins.

        Native detail files usually group many rows for the same read. Cache
        only the last raw query; noncontiguous rows still use the normal index.
        """
        key = (identifier, serial)
        if key != self._last_unique_key:
            targets = self.find(identifier, serial)
            self._last_unique_key = key
            self._last_unique_read = targets[0] if len(targets) == 1 else None
        return self._last_unique_read

    def _find(self, identifier, number):
        candidates = self.full.get(identifier, []) or self.tokens.get(identifier.split()[0], [])
        if number is not None:
            allowed = {read.id for read in self.serials.get(number, [])}
            candidates = [read for read in candidates if read.id in allowed]
        return tuple(candidates)
