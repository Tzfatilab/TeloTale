"""Validation helpers for workflow selection and input directories."""
from telotale.storage.bam_inspection import inspect_bam_directory
from pathlib import Path
from telotale.infrastructure.system.cancellation import WorkflowCancelled


def validate_input_directories(pod5, fastq, bam, *, check_cancelled=None, raise_io_errors=False):
    """Validate that selected directories contain files needed by each step.
    Args:
        pod5: Path to POD5 input directory.
        fastq: Path to FASTQ input directory.
        bam: Path to BAM input directory.
        check_cancelled: Optional cooperative cancellation/deadline callback.
        raise_io_errors: Preserve I/O exceptions for structured worker errors;
            the default retains the existing list-of-messages validation API.

    Returns:
        List of user-facing validation error strings.
    """
    errors = []

    def has_files(path, patterns):
        """Check whether a directory recursively contains files matching patterns.

        Args:
            path: File or directory path.
            patterns: Filename patterns or recorded search motifs for this operation.

        Returns:
            True when the selected path contains at least one matching input.
        """
        if not path:
            return False
        p = Path(path)
        if not p.exists():
            return False
        if p.is_file():
            return any(p.match(pattern) for pattern in patterns)
        from telotale.storage.inputs import input_files
        return next(input_files(p, patterns, check_cancelled=check_cancelled), None) is not None

    for value, patterns, label, missing in (
        (pod5, ['*.pod5'], 'POD5', 'POD5 directory has no .pod5 files'),
        (fastq, ['*.fastq', '*.fastq.gz', '*.fq', '*.fq.gz'], 'FASTQ', 'FASTQ directory has no FASTQ files'),
        (bam, ['*.bam'], 'BAM', 'BAM directory has no .bam files'),
    ):
        if not value:
            continue
        try:
            if not has_files(value, patterns):
                errors.append(missing)
        except (WorkflowCancelled, TimeoutError):
            raise
        except (OSError, ValueError, RuntimeError) as exc:
            if raise_io_errors and isinstance(exc, OSError):
                raise
            errors.append(f'Cannot read {label} input: {exc}')

    return errors


def validate_mode_inputs(inputs, selected_workflows, *, check_files=True, check_cancelled=None):
    """
    Validate selected workflows and input compatibility.

    Checks that required input types were selected and that
    input directories contain the expected file formats.

    Args:
        inputs (dict): Selected input paths.
        selected_workflows (set[str]): Selected workflows.
        check_files: False performs only lightweight selection validation.
        check_cancelled: Optional callback for filesystem validation.

    Returns:
        list[str]: Validation error messages, or an empty list if valid.
    """

    errors = []

    if not any(inputs.values()):
        errors.append("Please select an input directory.")
        return errors

    if "post_analysis" in selected_workflows:
        if selected_workflows != {"post_analysis"}:
            return ["Saved-project processing runs separately from Basecalling and NanoTel."]
        if not inputs.get("project"):
            return ["Provide a saved project or results folder."]
        if not check_files:
            return []
        try:
            from telotale.workflow.stages.project_sources import ProjectSources
            ProjectSources.inspect(inputs["project"], check_cancelled=check_cancelled)
        except (WorkflowCancelled, TimeoutError):
            raise
        except (OSError, ValueError, KeyError) as error:
            return [str(error)]
        return []
    if inputs.get("project"):
        return ["Use the CLI refilter (reanalyze) or reports command for a saved project."]

    # Basecalling requires POD5
    if (
        "basecalling" in selected_workflows
        and not inputs["pod5"]
    ):
        errors.append(
            "Basecalling requires POD5 input."
        )

    # NanoTel requires FASTQ/BAM
    # OR POD5 + basecalling
    if (
        "nanotel" in selected_workflows
        and not (
            inputs["fastq"]
            or inputs["bam"]
            or (
                inputs["pod5"]
                and "basecalling" in selected_workflows
            )
        )
    ):
        errors.append(
            "NanoTel requires FASTQ, BAM, or POD5 with basecalling."
        )

    if errors:
        return errors

    if not check_files:
        return []

    # POD5 validation
    if inputs["pod5"]:
        return validate_input_directories(
            pod5=inputs["pod5"],
            fastq=None,
            bam=None, check_cancelled=check_cancelled
        )

    # FASTQ validation
    if inputs["fastq"]:
        return validate_input_directories(
            pod5=None,
            fastq=inputs["fastq"],
            bam=None, check_cancelled=check_cancelled
        )

    # BAM validation
    if inputs["bam"]:
        return validate_input_directories(
            pod5=None,
            fastq=None,
            bam=inputs["bam"], check_cancelled=check_cancelled
        )

    return errors
