"""
Workflow Operator Module
========================
Orchestrates the complete workflow by coordinating all processor classes.
Routes fresh inputs and saved projects through shared processors and analysis.
"""

from pathlib import Path
from telotale.storage.inputs import input_files as find_input_files
from contextlib import nullcontext
import tempfile
from typing import Any, Dict, Optional

from telotale.workflow.stages.aligner import AlignmentProcessor
from telotale.contracts.stages import WorkflowContext, ProcessorResult
from telotale.workflow.stages.basecaller import BasecallerProcessor
from telotale.workflow.stages.demuxer import DemuxProcessor
from telotale.workflow.stages.nanotel import NanoTelProcessor
from telotale.workflow.stages.post_analyzer import PostAnalyzer
from telotale.infrastructure.system.cancellation import WorkflowCancelled


class WorkflowOperator:
    """
    Main workflow orchestrator that coordinates all processing steps.
    Responsibilities:
    - Execute complete workflows (POD5 ג†’ analysis, FASTQ ג†’ analysis)
    - Execute single process steps
    - Manage processor dependencies and data flow
    - Handle errors and logging
    - Track workflow state

    Fresh runs execute the required preparation and detection stages before
    entering the shared post-analysis tail. Recalculation restores saved inputs
    and enters that same tail without repeating basecalling or NanoTel detection.
    """

    def __init__(self, context: WorkflowContext):
        """Initialize workflow operator with context.
        Args:
            context: WorkflowContext with all shared resources

        Returns:
            None; initializes the instance.
        """
        self.context = context

        # Initialize all processors
        self.basecaller = BasecallerProcessor(context)
        self.demuxer = DemuxProcessor(context)
        self.nanotel = NanoTelProcessor(context)
        self.aligner = AlignmentProcessor(context)
        self.post_analyzer = PostAnalyzer(context)

        # Track workflow state
        self.results: Dict[str, ProcessorResult] = {}

    STEP_DETAILS = {
        'Basecalling': (
            'Converts POD5 signal',
            'basecalled reads',
        ),
        'Demultiplexing': (
            'Separates reads by barcode',
            'barcode-specific read folders',
        ),
        'Basecalling and demultiplexing': (
            'Basecalls and separates reads by barcode through a pipe',
            'barcode-specific FASTQ files without intermediate BAM files',
        ),
        'NanoTel analysis': (
            'Measures telomere features',
            'barcode-specific NanoTel summaries',
        ),
        'Alignment': (
            'Aligns reads to the reference genome',
            'aligned reads and mapping results',
        ),
        'Post-analysis': (
            'Builds the requested analysis results',
            'tables and summary reports',
        ),
    }

    # ------------------------------ Internal helpers ------------------------------
    def _run_step(self, key: str, label: str, processor: Any,
                  *args: Any, step: Optional[str] = None,
                  **kwargs: Any) -> Optional[ProcessorResult]:
        """Execute a processor, store its result, and check for success.
        Args:
            key: Name under which to store the result.
            label: Human-readable step name used in the error message.
            processor: Processor instance whose ``execute`` will be called.
            *args, **kwargs: Arguments forwarded to ``processor.execute``.
            step: Optional[str]; optional stage label included in progress messages. Default: None.
            args: Any; command-line arguments or forwarded positional arguments.
            kwargs: Any; keyword arguments forwarded to the underlying operation.

        Returns:
            The ProcessorResult on success, or None on failure (after logging).
        """
        self.context.command_executor.check_cancelled()
        title = f"{step}: {label}" if step else label
        self.context.logger.section_header(title)
        description, output = self.STEP_DETAILS.get(label, (None, None))
        if description:
            self.context.logger.info(f"{description}; creates {output}.")

        result = processor.execute(*args, **kwargs)
        self.context.command_executor.check_cancelled()
        self.results[key] = result
        if not result.success:
            self.context.logger.error(f"Workflow stopped: {label} failed")
            return None
        return result

    def _log_inputs(self, input_path: str, organism: Optional[str]) -> None:
        """Log the standard input/organism header lines.

        Args:
            input_path: str; input path.
            organism: Optional[str]; organism label selecting reference and analysis defaults.

        Returns:
            None.
        """
        self.context.logger.section_header("Run details")
        self.context.logger.info(f"Input: {input_path}")
        self.context.logger.info(f"Organism: {organism}")

    def _finish_success(self) -> bool:
        """Log the success banner and print the run summary.

        Inputs:
            None; uses instance state.

        Returns:
            bool: Boolean result.
        """
        nanotel = self.results.get('nanotel')
        failed = nanotel.get_statistic('failed_barcodes', 0) if nanotel else 0
        report = self.results.get('report')
        warnings = failed or (report is not None and not report.success)
        self.context.logger.section_header(
            'WORKFLOW COMPLETED WITH WARNINGS' if warnings else 'WORKFLOW COMPLETED SUCCESSFULLY')
        if failed:
            names = [barcode for barcode, ok in nanotel.get_statistic('barcode_results', {}).items() if not ok]
            self.context.logger.warning(
                f"Failed NanoTel barcodes excluded from mapping and reports: {', '.join(names)}")
        self._print_workflow_summary()
        return True

    def _basecall_and_demultiplex(self, pod5_input: str, organism: Optional[str],
                                 align_during_basecalling: bool, require_bam: bool = False
                                 ) -> Optional[Path]:
        """Return barcode-separated BAM or directly emitted FASTQ from POD5.

        BAM is retained whenever alignment or modifications require it. NanoTel
        reads that BAM directly; no additional FASTQ copies are generated.

        Args:
            pod5_input: POD5 input file or directory.
            organism: Organism selecting reference and analysis defaults.
            align_during_basecalling: Request aligned Dorado BAM output.
            require_bam: Retain BAM for downstream stages such as methylation.
        """
        config = self.context.config_manager
        basecalling = config.get_basecalling_params()
        modifications = basecalling.get('modified_bases', '5mCG_5hmCG')
        emit_fastq = not (align_during_basecalling or require_bam or modifications)
        demux_kit = config.get_demuxing_params().get('kit_name')
        kit = demux_kit or basecalling.get('kit_name')
        if emit_fastq and not kit:
            self.context.logger.error(
                'Select a barcode kit in basecalling or demultiplexing before running '
                'barcode analysis. No basecalling or intermediate BAM files were created.'
            )
            return None
        if emit_fastq and (not basecalling.get('no_trim', True) or not demux_kit):
            if not self.basecaller.validate_inputs(pod5_input, organism, False):
                return None
            self.context.logger.info(
                'Classifying barcodes before trimming and streaming directly to FASTQ demultiplexing; '
                'no intermediate BAM or SAM files are saved.'
            )
            command = self.basecaller.build_classified_stream(pod5_input, organism, kit)
            result = self._run_step('demuxer', 'Basecalling and demultiplexing', self.demuxer,
                                    '-', input_format='fastq', upstream_command=command, classified=True)
            if result is None:
                return None
            output = result.get_output('output_dir')
            return output
        if emit_fastq:
            self.context.logger.info(
                "No mapping or modification data required: basecalling and demultiplexing "
                "directly to FASTQ; no intermediate BAM files are saved."
            )
        result = self._run_step('basecaller', 'Basecalling', self.basecaller,
                                 pod5_input, organism, align_during_basecalling,
                                 emit_fastq=emit_fastq)
        if result is None:
            return None
        basecalled_reads = result.get_output('fastq' if emit_fastq else 'bam')

        result = self._run_step('demuxer', 'Demultiplexing', self.demuxer,
                                 str(basecalled_reads),
                                 **({'input_format': 'fastq'} if emit_fastq else {}))
        if result is None:
            return None
        return result.get_output('output_dir')

    def _prepare_sequence_input(self, input_path: str) -> Optional[Any]:
        """Prepare barcode-separated sequence input, keeping BAM input direct.

        Args:
            input_path: str; input path.

        Returns:
            Prepared BAM/FASTQ input path, or None when preparation fails.
        """
        path = Path(input_path)
        input_files = [path] if path.is_file() else list(find_input_files(path))
        bam_files = [file for file in input_files
                     if file.is_file() and file.suffix.lower() == ".bam"]
        fastq_files = [file for file in input_files
                       if file.is_file() and self.demuxer._is_fastq_file(file)]

        if bam_files and not fastq_files:
            return input_path

        if bam_files and fastq_files:
            raise ValueError('Mixed BAM and FASTQ input: select one source format to avoid duplicate reads.')

        if fastq_files:
            barcode_dirs = ([directory for directory in path.iterdir()
                             if directory.is_dir()
                             and self.context.barcode_manager.extract_barcode(directory.name)
                             and any(file.is_relative_to(directory) for file in fastq_files)]
                            if path.is_dir() else [])
            if barcode_dirs:
                if any(file.parent == path for file in fastq_files):
                    self.context.logger.error(
                        "FASTQ input mixes barcode folders with unsplit files; "
                        "separate the inputs before analysis"
                    )
                    return None
                return input_path

            self.context.logger.info("Unsplit FASTQ input detected - demultiplexing...")
            result = self._run_step('demuxer', 'Demultiplexing', self.demuxer,
                                    input_path, input_format="fastq")
            if result is None:
                return None
            return result.get_output('output_dir')

        return input_path

    def _log_methylation_outputs(self, result: ProcessorResult) -> None:
        """Log methylation outputs without defining the R output structure here.

        Args:
            result: ProcessorResult; result produced by the preceding operation.

        Returns:
            None.
        """
        methylation_dir = result.get_output('methylation_output')
        if not methylation_dir:
            return

        methylation_dir = Path(methylation_dir)

        if not methylation_dir.exists():
            self.context.logger.info(
                "Methylation analysis was skipped because no mapped methylation input was produced."
            )
            return

        output_files = sorted(path for path in methylation_dir.rglob("*") if path.is_file())
        if not output_files:
            self.context.logger.info(
                "Methylation analysis completed with no output files."
            )
            self.context.logger.info(
                "Review the mapping results and confirm that mapped BAM files contain modified-base tags."
            )
            return

        self.context.logger.section_header("Modification Results")
        self.context.logger.info(f"Methylation output: {methylation_dir}")

        for path in output_files[:10]:
            self.context.logger.info(f"  {path.relative_to(methylation_dir)}")
        if len(output_files) > 10:
            remaining = len(output_files) - 10
            self.context.logger.info(f"  ... and {remaining} more file(s)")

    def run_post_analysis(self, run_filtration=True, run_mapping=False,
                          run_methylation=False, *, source=None,
                          check_cancelled=None, step=None, alignment_plan=None):
        """Shared pipeline tail for normal runs and existing-project recovery.

        Source restoration is only needed when entering from a previous project;
        filtering and mapping use PostAnalyzer. Report publication completes here
        for both CLI and GUI callers, including refiltering of saved results.

        Args:
            run_filtration: Whether to filter exported NanoTel measurements. Default: True.
            run_mapping: Whether to run chromosome mapping. Default: False.
            run_methylation: Whether to run modified-base analysis. Default: False.
            source: Existing source artifact or source data. Default: None.
            check_cancelled: Callback raising when workflow cancellation is requested. Default: None.
            step: Optional stage label included in progress messages. Default: None.
            alignment_plan: Observed alignment provenance for this run, when available.

        Returns:
            ProcessorResult on success, or None when post-analysis fails.
        """
        check_cancelled = check_cancelled or self.context.command_executor.check_cancelled
        if source is not None:
            check_cancelled()
            source.restore(self.context, check_cancelled)
            if run_mapping:
                source.prepare_mapping(self, check_cancelled)
        check_cancelled()
        reference_options = {}
        if alignment_plan is not None:
            reference_options['alignment_reference_verified'] = alignment_plan.reference_verified
        elif source is not None:
            verified = source.settings.get('mapping_analysis', {}).get('reference_verified')
            if type(verified) is bool:
                reference_options['alignment_reference_verified'] = verified
        result = self._run_step('post_analyzer', 'Post-analysis', self.post_analyzer,
                               run_filtration=run_filtration, run_mapping=run_mapping,
                               run_methylation=run_methylation, step=step, **reference_options)
        analysis_enabled = self.context.config_manager.get_post_analysis_params().get('run_nanotel_analysis', True)
        if result is None:
            self._recover_post_analysis_failure(run_filtration, run_mapping, run_methylation)
            return None
        if not run_filtration or not analysis_enabled:
            return result
        try:
            from telotale.reports.publication import publish_completed_reports
            outputs = publish_completed_reports(self.context)
            check_cancelled()
            result.output_paths.update(outputs)
            if self.context.config_manager.get_nanotel_params().get('summary_only', False):
                result.output_paths.update(nanotel_summary_workbook=outputs['nanotel_workbook'],
                                           nanotel_filtered=outputs['nanotel_workbook'])
            self.results['report'] = ProcessorResult(True, output_paths=outputs)
            self.context.logger.info(f"Dashboard: {outputs['dashboard']}")
            self.context.logger.info(f"NanoTel summary (Excel): {outputs['nanotel_workbook']}")
            self.context.logger.info(f"Barcode summary (PDF): {outputs['barcode_summary_pdf']}")
        except WorkflowCancelled:
            raise
        except Exception as exc:
            import traceback
            self.context.logger.error(f'Dashboard/Excel export could not be completed: {exc}')
            self.context.logger.error(traceback.format_exc(), gui_visible=False)
            self.results['report'] = ProcessorResult(False, error=str(exc))
            self.context.logger.warning('Scientific analysis completed; reports can be rebuilt from the saved project.')
            return result  # Report failure is recorded separately from scientific success.
        return result

    def _recover_post_analysis_failure(self, run_filtration, run_mapping, run_methylation):
        """Coordinate independent filtering/recovery when another prerequisite fails."""
        if not self.context.config_manager.get_nanotel_params().get('summary_only', False):
            return
        failure = self.results.get('post_analyzer')
        if failure is None:
            return
        if failure.get_statistic('failure_phase') == 'validation' and not run_filtration:
            return
        from telotale.reports.summary import publish_summary_report, recovery_workbook
        if (failure.get_statistic('failure_phase') == 'validation' and run_filtration
                and (run_mapping or run_methylation)):
            filtering = self.post_analyzer.execute(True, False, False)
            if filtering.success:
                try:
                    workbook = publish_summary_report(self.context)
                    self.context.logger.info(f'NanoTel Excel summary saved despite mapping validation failure: {workbook}')
                except WorkflowCancelled:
                    raise
                except Exception as error:
                    self.context.logger.warning(f'Summary report export failed after analysis completed: {error}')
                return
        workbook = recovery_workbook(self.context)
        if workbook is not None:
            self.context.logger.info(f'NanoTel Excel summary saved before the later failure: {workbook}')

    # ------------------------------ Full workflows ------------------------------

    def run_pod5_workflow(self, pod5_input: str, organism: str = "mouse",
                          methylation_enabled: bool = False,
                          align_during_basecalling: bool = False,
                          run_mapping: bool = False) -> bool:
        """Execute complete workflow starting from POD5 files.
        Workflow: POD5 ג†’ basecall ג†’ demux ג†’ nanotel ג†’ align ג†’ post-analysis (all)
        Args:
            pod5_input: Path to POD5 input (file or directory)
            organism: Organism type ('mouse' or 'human')
            run_mapping: Map NanoTel reads even without basecalling alignment.
            methylation_enabled: bool; whether modified-base analysis is enabled. Default: False.
            align_during_basecalling: bool; whether Dorado should align reads while basecalling. Default: False.

        Returns:
            True if entire workflow succeeds, False otherwise
        """
        self.context.logger.section_header("POD5 COMPLETE WORKFLOW")
        self._log_inputs(pod5_input, organism)

        sequence_input = self._basecall_and_demultiplex(
            pod5_input, organism, align_during_basecalling, require_bam=methylation_enabled)
        if sequence_input is None:
            return False

        plan = self.aligner.plan_input(str(sequence_input), organism,
            mapping_requested=run_mapping or align_during_basecalling or methylation_enabled,
            methylation_required=methylation_enabled, subtelomeric_queries=not methylation_enabled,
            trusted_reference=align_during_basecalling)
        do_mapping = plan.mapping_enabled
        if not self._run_detection_and_alignment(str(sequence_input), organism,
                do_mapping=do_mapping, subtelomeric=plan.subtelomeric,
                alignment_input=str(sequence_input), alignment_kwargs={'alignment_plan': plan}):
            return False

        # Post-analysis (filtration, plus mapping when requested and methylation when enabled)
        result = self.run_post_analysis(
                                run_filtration=True,
                                run_mapping=do_mapping,
                                run_methylation=methylation_enabled, alignment_plan=plan)
        if result is None:
            return False
        if methylation_enabled:
            self._log_methylation_outputs(result)

        return self._finish_success()

    def run_basecalling(self, pod5_input: str, organism: str = None,
                        align_during_basecalling: bool = False) -> bool:
        """Execute the basecalling portion of the workflow.
        Workflow: POD5 -> basecall -> optional demultiplexing; retain BAM or native FASTQ.
        Args:
            pod5_input: Path to POD5 input (file or directory)
            organism: str; organism label selecting reference and analysis defaults. Default: None.
            align_during_basecalling: bool; whether Dorado should align reads while basecalling. Default: False.

        Returns:
            True if entire workflow succeeds, False otherwise
        """
        self.context.logger.section_header("POD5 BASECALLING WORKFLOW")
        self._log_inputs(pod5_input, organism)

        config = self.context.config_manager
        if not (config.get_demuxing_params().get('kit_name') or config.get_basecalling_params().get('kit_name')):
            self.context.logger.info('No barcode kit selected: saving unsplit basecalled reads without demultiplexing.')
            return self._run_step('basecaller', 'Basecalling', self.basecaller,
                                  pod5_input, organism, align_during_basecalling) is not None

        return self._basecall_and_demultiplex(
            pod5_input, organism, align_during_basecalling) is not None


    def run_nanotel_workflow(self, path_input: str, organism: str = "mouse",
                             run_mapping: bool = False,
                             has_methylation: bool = False,
                             bam_is_aligned: bool = False) -> bool:
        """Execute workflow starting from FASTQ files (from MinKNOW) or BAM files.
        Workflow: BAM/FASTQ -> NanoTel -> optional mapping -> post-analysis.
        BAM input is read directly; modified-base analysis uses the retained BAM.
        FASTQ can provide sequences and mapping, but has no methylation tags.
        Args:
            path_input: Path to FASTQ or BAM directory
            organism: Organism type ('mouse' or 'human')
            run_mapping: bool; whether to run chromosome mapping. Default: False.
            has_methylation: bool; whether downstream processing requires modification tags. Default: False.
            bam_is_aligned: bool; whether the selected BAM already contains alignments. Default: False.

        Returns:
            True if workflow succeeds, False otherwise
        """
        self.context.logger.section_header("BAM/FASTQ analysis workflow")
        self._log_inputs(path_input, organism)

        prepared = self._prepare_sequence_input(path_input)
        if prepared is None:
            return False
        sequence_input = prepared
        original_input = Path(path_input)
        has_bam_input = (original_input.is_file() and original_input.suffix.lower() == '.bam'
                         or any(find_input_files(original_input, ('*.bam',))))
        if has_methylation and not has_bam_input:
            raise ValueError('Methylation requires the original BAM with modified-base tags, not FASTQ.')
        # GUI/CLI hints do not authorize reuse or remapping. Inspect each actual
        # input before detection, and carry the resulting plan into the stage.
        plan = self.aligner.plan_input(path_input, organism, mapping_requested=run_mapping,
            methylation_required=has_methylation, subtelomeric_queries=not has_methylation)
        do_mapping = plan.mapping_enabled
        total_steps = 3 if do_mapping else 2
        if not self._run_detection_and_alignment(sequence_input, organism,
                do_mapping=do_mapping, subtelomeric=plan.subtelomeric,
                alignment_input=path_input, alignment_kwargs={'alignment_plan': plan},
                nanotel_step=f'Step 1/{total_steps}', alignment_step=f'Step 2/{total_steps}'):
            return False

        final_step = total_steps
        run_methylation = has_methylation and do_mapping
        result = self.run_post_analysis(
                                run_filtration=True,
                                run_mapping=do_mapping,
                                run_methylation=run_methylation,
                                step=f"Step {final_step}/{total_steps}", alignment_plan=plan)
        if result is None:
            return False
        if run_methylation:
            self._log_methylation_outputs(result)

        return self._finish_success()

    def _run_detection_and_alignment(self, sequence_input, organism, *, do_mapping,
                                     subtelomeric, alignment_input,
                                     alignment_kwargs=None, nanotel_step=None,
                                     alignment_step=None):
        """Share detection/export/alignment and temporary-file ownership.

        Only fresh mapping without methylation requests cut FASTA from NanoTel.
        Full-read methylation BAMs keep their existing path and modification
        tags. All temporary cut sequences are removed on success, failure or
        cancellation, after Minimap2 has consumed them.
        """
        scratch = None
        if subtelomeric:
            scratch = self.context.path_manager.get_processing_dir_path() / 'subtelomeric_input'
            scratch.mkdir(parents=True, exist_ok=True)
        lifetime = (tempfile.TemporaryDirectory(prefix='mapping-', dir=scratch)
                    if subtelomeric else nullcontext(None))
        with lifetime as query_dir:
            detector_kwargs = {'subtelomeric_output_dir': query_dir} if subtelomeric else {}
            if nanotel_step is not None:
                detector_kwargs['step'] = nanotel_step
            if self._run_step('nanotel', 'NanoTel analysis', self.nanotel,
                              str(sequence_input), **detector_kwargs) is None:
                return False
            if do_mapping:
                kwargs = dict(alignment_kwargs or {})
                if subtelomeric:
                    kwargs['nanotel_sources'] = self.nanotel.mapping_sources
                if not subtelomeric:
                    kwargs['barcode_inputs'] = self.nanotel.barcode_inputs
                if alignment_step is not None:
                    kwargs['step'] = alignment_step
                if self._run_step('aligner', 'Alignment', self.aligner,
                                  str(alignment_input), organism, **kwargs) is None:
                    return False
        return True

    # ------------------------------ Single-step workflows ------------------------------

    def run_nanotel_only(self, fastq_input: str) -> bool:
        """
        Execute only NanoTel analysis.
        Args:
            fastq_input: Path to FASTQ directory
        Returns:
            True if succeeds, False otherwise
        """
        self.context.logger.section_header("NANOTEL ANALYSIS ONLY")
        result = self._run_step('nanotel', 'NanoTel analysis', self.nanotel, fastq_input)
        if result is not None:
            self.context.logger.info("OK NanoTel analysis completed")
            if self.context.config_manager.get_nanotel_params().get('summary_only', False):
                # The summary workbook depends on the filtration step, even
                # when the CLI command requests NanoTel without mapping.
                result = self.run_post_analysis(
                    run_filtration=True, run_mapping=False, run_methylation=False,
                )
                if result is None:
                    return False
                self.context.logger.info(
                    f"Output: {result.get_output('nanotel_summary_workbook')}"
                )
            else:
                self.context.logger.info(f"Output: {result.get_output('nanotel_output')}")
        return result is not None

    def run_alignment_only(self, fastq_input: str, organism: str = "mouse") -> bool:
        """
        Execute only alignment.
        Args:
            fastq_input: Path to FASTQ directory
            organism: Organism type ('mouse' or 'human')
        Returns:
            True if succeeds, False otherwise
        """
        self.context.logger.section_header("ALIGNMENT ONLY")
        result = self._run_step('aligner', 'Alignment', self.aligner, fastq_input, organism)
        if result is not None:
            self.context.logger.info("OK Alignment completed")
            self.context.logger.info(f"Output: {result.get_output('aligned_dir')}")
        return result is not None

    def run_post_analysis_only(self, run_filtration: bool = True,
                            run_mapping: bool = True,
                            run_methylation: bool = True) -> bool:
        """
        Execute only post-analysis pipeline.
        This requires that previous steps have been completed:
        - For filtration: NanoTel summary.csv files must exist
        - For mapping/methylation: Aligned BAMs with methylation data must exist
        Args:
            run_filtration: If True, run NanoTel filtration
            run_mapping: If True, run mapping analysis
            run_methylation: If True, run methylation analysis
        Returns:
            True if succeeds, False otherwise
        """
        self.context.logger.section_header("POST-ANALYSIS ONLY")
        result = self.run_post_analysis(
                                run_filtration=run_filtration,
                                run_mapping=run_mapping,
                                run_methylation=run_methylation)
        if result is not None:
            self.context.logger.info("Post-analysis completed")
            if run_filtration:
                self.context.logger.info(f"Filtered summaries: {result.get_output('nanotel_filtered')}")
            if run_mapping:
                self.context.logger.info(f"Mapping output: {result.get_output('mapping_output')}")
            if run_methylation:
                self._log_methylation_outputs(result)
        return result is not None

    # ------------------------------ Result accessors / utilities ------------------------------

    def _print_workflow_summary(self) -> None:
        """Print summary of workflow execution.

        Inputs:
            None; uses instance state.

        Returns:
            None.
        """
        self.context.logger.info("\n=== WORKFLOW SUMMARY ===")
        for processor_name, result in self.results.items():
            status = "SUCCESS" if result.success else "FAILED"
            self.context.logger.info(f"{processor_name}: {status}")
            if result.success and result.statistics:
                for key, value in result.statistics.items():
                    self.context.logger.info(f"  {key}: {value}")

    def get_result(self, processor_name: str) -> Optional[ProcessorResult]:
        """
        Get result from a specific processor.
        Args:
            processor_name: Name of the processor
        Returns:
            ProcessorResult if found, None otherwise
        """
        return self.results.get(processor_name)

    def get_all_results(self) -> Dict[str, ProcessorResult]:
        """Get all processor results.
        Returns:
            Dictionary of all results

        Inputs:
            None; uses instance state.
        """
        return self.results.copy()

    def clear_results(self) -> None:
        """Clear all stored results.

        Inputs:
            None; uses instance state.

        Returns:
            None.
        """
        self.results.clear()

    def __repr__(self) -> str:
        """String representation of operator.

        Inputs:
            None; uses instance state.

        Returns:
            Readable string describing the instance.
        """
        completed_steps = len(self.results)
        return f"WorkflowOperator(trial={self.context.path_manager.trial_name}, completed_steps={completed_steps})"
