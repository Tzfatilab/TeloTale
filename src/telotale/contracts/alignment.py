"""Alignment observations and decisions shared by workflow stages."""
from __future__ import annotations
from dataclasses import dataclass
from enum import Enum
from pathlib import Path


class AlignmentAction(str, Enum):
    SKIP = 'skip'
    ALIGN = 'align'
    REUSE = 'reuse'


@dataclass(frozen=True)
class BamMetadata:
    """Observed primary counts, not an inference from @SQ or GUI hints."""
    path: Path
    barcode: str
    mapped: int | None = None
    unmapped: int | None = None
    sort_order: str = 'unknown'
    header: tuple[str, ...] = ()
    signature: tuple[int, int, int, int] | None = None
    mapped_records: int | None = None

    @property
    def has_alignment(self):
        return (self.mapped_records if self.mapped_records is not None else self.mapped or 0) > 0

    @property
    def mapping_status(self):
        if self.mapped is None or self.unmapped is None:
            return 'unknown'
        if self.has_alignment and self.unmapped:
            return 'partial'
        return 'mapped' if self.has_alignment else 'unmapped'


@dataclass(frozen=True)
class BamDecision:
    metadata: BamMetadata
    action: AlignmentAction
    needs_sort: bool = False


@dataclass(frozen=True)
class AlignmentPlan:
    """Immutable alignment decisions and identity of the selected FASTA.

    ``reference_verified`` permits reference-dependent metadata; it does not
    determine whether existing mapped records may be reused.
    """
    input_type: str
    mapping_enabled: bool
    subtelomeric: bool = False
    bams: tuple[BamDecision, ...] = ()
    message: str = ''
    reference_verified: bool = False
