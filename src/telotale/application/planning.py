"""Choose scientific operations and read-processing dependencies centrally."""

def _derive_analysis_flags(
        *,
        bam_path: str,
        bam_is_aligned,
        bam_has_modifications,
        methylation_type: str,
        chromosome_mapping: bool,
        nanotel_mapping: bool,
        run_bam_methylation: bool = False,
) -> dict:
    """Normalize requested stages; alignment policy inspects actual BAMs later."""
    if bam_path:
        # Modified-base calls exist before alignment too. Mapping is required
        # to place them in reference coordinates; keep the original tagged BAM.
        if run_bam_methylation and bam_has_modifications is not True:
            raise ValueError("Display methylation requires modification tags (MM/ML) detected in BAM input.")
        has_methylation = bool(run_bam_methylation)
        # Mapping permission remains explicit. Reuse and downstream prerequisites
        # are resolved from per-file observations by workflow.alignment_policy.
    else:
        has_methylation = str(methylation_type or "").strip().lower() != "none"

    return {
        "has_methylation": has_methylation,
        "align_during_basecalling": chromosome_mapping,
        "nanotel_mapping": nanotel_mapping,
    }


def _dispatch_workflow(
        *,
        operator,
        context,
        pod5_path: str,
        fastq_path: str,
        bam_path: str,
        organism: str,
        do_basecalling: bool,
        do_nanotel: bool,
        log,
        check_cancelled,
        has_methylation: bool,
        align_during_basecalling: bool,
        nanotel_mapping: bool,
        bam_is_aligned,
        operation='automatic',
        run_filtration=True,
):
    """Dispatch one normalized operation through the shared stage engine."""
    from telotale.application.models import RunOperation
    operation = RunOperation(operation)
    if operation == RunOperation.AUTOMATIC:
        operation = (RunOperation.POD5 if do_basecalling and do_nanotel else
                     RunOperation.BASECALL if do_basecalling else
                     RunOperation.READS if do_nanotel else RunOperation.AUTOMATIC)
    check_cancelled()
    if operation == RunOperation.POD5:
        return operator.run_pod5_workflow(pod5_path, organism=organism,
            methylation_enabled=has_methylation, align_during_basecalling=align_during_basecalling,
            run_mapping=nanotel_mapping)
    if operation == RunOperation.BASECALL:
        if not pod5_path:
            log('POD5 Workflow selected but no POD5 path provided.')
            return False
        return operator.run_basecalling(pod5_path, organism=organism,
                                         align_during_basecalling=align_during_basecalling)
    if operation == RunOperation.READS:
        selected_input = bam_path or fastq_path
        if not selected_input:
            log('NanoTel Workflow selected but no FASTQ/BAM path provided.')
            return False
        return operator.run_nanotel_workflow(selected_input, organism=organism,
            run_mapping=nanotel_mapping, has_methylation=has_methylation,
            bam_is_aligned=bool(bam_is_aligned))
    if operation == RunOperation.DETECTION:
        return operator.run_nanotel_only(fastq_input=fastq_path or bam_path)
    if operation == RunOperation.ALIGNMENT:
        return operator.run_alignment_only(fastq_input=fastq_path or bam_path, organism=organism)
    if operation == RunOperation.POST_ANALYSIS:
        return operator.run_post_analysis_only(run_filtration=run_filtration,
            run_mapping=nanotel_mapping, run_methylation=has_methylation)
    return None
