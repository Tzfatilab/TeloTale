"""The authoritative alignment policy; no widgets, subprocesses or file writes."""
from telotale.contracts.alignment import AlignmentAction, AlignmentPlan, BamDecision
from telotale.infrastructure.external_tools.reference_identity import header_matches_reference


def plan_alignment(*, input_type, mapping_requested=False, methylation_required=False,
                   bams=(), reference=None, subtelomeric_queries=False,
                   mode='new', trusted_reference=False):
    """Choose reuse/alignment/skip from observed facts and explicit requirements.

    Existing mapped records retain their own reference coordinates. Selected
    FASTA identity controls reference-dependent annotations and exports, not
    permission to reuse those records. Saved sources are never realigned.
    """
    if mode == 'reports':
        return AlignmentPlan(input_type, False, message='Reports only: alignment is not run.')
    if mode == 'refilter':
        return AlignmentPlan('bam', bool(bams), bams=tuple(BamDecision(bam, AlignmentAction.REUSE) for bam in bams),
                             message='Reusing saved alignment provenance; no realignment.')
    if input_type != 'bam':
        enabled = bool(mapping_requested or methylation_required)
        return AlignmentPlan(input_type, enabled, enabled and subtelomeric_queries,
                             message='Mapping requested.' if enabled else 'Mapping skipped - no mapping requested.',
                             reference_verified=enabled)
    if not bams:
        raise ValueError('No barcode BAM files available for alignment planning.')
    for bam in bams:
        if (type(bam.mapped) is not int or type(bam.unmapped) is not int
                or bam.mapped < 0 or bam.unmapped < 0 or bam.mapped + bam.unmapped == 0
                or (bam.mapped_records is not None and (type(bam.mapped_records) is not int
                    or bam.mapped_records < bam.mapped))):
            raise ValueError(f'{bam.path.name}: no usable primary mapping metadata; check the BAM or remove an empty input.')
    mapped = [bam for bam in bams if bam.has_alignment]
    reference_verified = bool(reference) and all(
        header_matches_reference(bam.header, reference, require_digest=not trusted_reference)
        for bam in mapped)
    if mapped and len(mapped) != len(bams):
        raise ValueError('Input contains separate mapped and unmapped BAM files. Existing alignments will not be remapped. '
                         'Run the unmapped files separately with Run mapping, then supply a consistently aligned input set.')
    if mapped:
        return AlignmentPlan('bam', True, bams=tuple(BamDecision(bam, AlignmentAction.REUSE,
                    needs_sort=bam.sort_order != 'coordinate') for bam in bams),
                    message=('Existing alignment detected - reusing BAM.' if reference_verified else
                        'Existing alignment detected - reusing BAM in its original reference coordinates; '
                        'selected FASTA identity is unverified, so reference-dependent annotations are unavailable.'),
                    reference_verified=reference_verified)
    if methylation_required and not mapping_requested:
        raise ValueError('No valid alignment detected - mapping is required for methylation. '
                         'Select Run mapping (CLI: --mapping) or provide a compatible mapped BAM. No alignment was started.')
    if not mapping_requested:
        return AlignmentPlan('bam', False, bams=tuple(BamDecision(bam, AlignmentAction.SKIP) for bam in bams),
                             message='Mapping skipped - no mapping requested.')
    return AlignmentPlan('bam', True, subtelomeric_queries,
                         tuple(BamDecision(bam, AlignmentAction.ALIGN) for bam in bams),
                         'No valid alignment detected - explicitly requested mapping will run.', reference_verified=True)
