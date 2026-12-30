"""
Post-analysis Processor Module
===========================

Runs Python post-analysis for NanoTel filtering, mapping and methylation.
"""

from pathlib import Path
from typing import Dict, Optional
import subprocess
import json
import sys
from telotale.storage.labels import barcode_from_summary_filename
from telotale.contracts.stages import ProcessorBase, ProcessorResult, WorkflowContext
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.infrastructure.external_tools.shell import format_command
from telotale.infrastructure.configuration.snapshots import PIPELINE_CONFIG_NAME

class PostAnalyzer(ProcessorBase):
    """Run Python filtering, mapping and methylation post-analysis.

    NanoTel summaries supply filtration inputs; aligned BAMs supply mapping and
    methylation inputs. Modkit performs external pileup, then Python processes
    and plots its BED output. Configuration comes from the shared ConfigManager.
    """

    def __init__(self, context: WorkflowContext):
        """Initialize the post-analysis processor.

        Args:
            context: WorkflowContext with all shared resources

        Returns:
            None; initializes the instance.
        """
        super().__init__(context)

        # Use PathManager's directory structure
        # NanoTel raw output and filtered summaries go to results/nanotel/.
        self.nanotel_output_dir = self.context.path_manager.get_nanotel_output_dir_path()

        # post-analysis outputs share the results/ folder with NanoTel.
        self.post_analysis_dir = self.context.path_manager.get_post_analysis_dir_path()
        self.reports_dir = self.context.path_manager.get_reports_dir_path()
        self.mapping_output_dir = self.context.path_manager.get_mapping_output_dir_path()
        self.methylation_output_dir = self.context.path_manager.get_methylation_output_dir_path()

    def validate_inputs(self, run_filtration: bool = True,
                       run_mapping: bool = True,
                       run_methylation: bool = True) -> bool:
        """
        Validate prerequisites for the requested post-analysis steps.

        Args:
            run_filtration: If True, validate NanoTel filtration prerequisites
            run_mapping: If True, validate mapping analysis prerequisites
            run_methylation: If True, validate methylation analysis prerequisites

        Returns:
            True if validation passes, False otherwise
        """
        self.context.logger.info("Validating post-analysis prerequisites...")

        # Methylation calculations use Python; pileup still needs the external tool.
        if run_methylation and not self.context.validate_tools(['modkit']):
            self.context.logger.error("modkit not found. Methylation pileup requires modkit.")
            return False

        # Validate NanoTel filtration prerequisites (needs summary.csv files)
        if run_filtration:
            if not self._validate_nanotel_summaries():
                return False

        # Validate mapping/methylation prerequisites.
        if run_mapping or run_methylation:
            if not self._validate_aligned_bams():
                return False
        if run_methylation:
            if not self._check_bam_methylation():
                return False

        # Ensure only the output directories needed for this run exist.
        self.post_analysis_dir.mkdir(parents=True, exist_ok=True)
        if run_mapping:
            self.mapping_output_dir.mkdir(parents=True, exist_ok=True)

        self.context.logger.info("OK All post-analysis prerequisites validated")
        return True

    def execute(self, run_filtration: bool = True,
                run_mapping: bool = True,
                run_methylation: bool = True, *,
                alignment_reference_verified: Optional[bool] = None) -> ProcessorResult:
        """Run post-analysis while retaining alignment reference provenance.

        ``alignment_reference_verified=False`` keeps the BAM's local coordinates
        and excludes the selected FASTA from Modkit and genomic annotations.
        None preserves saved/default behavior for existing standalone callers.
        """
        self.log_start()
        # Validation may fail after NanoTel produced results worth preserving.
        nanotel_params = self.context.config_manager.get_nanotel_params()
        self.context.logger.info("Preparing post-analysis...")
        if not self.validate_inputs(run_filtration, run_mapping, run_methylation):
            return self._validation_failure()

        try:
            pipeline_config = self._base_pipeline_config()
            nanotel_params = self.context.config_manager.get_nanotel_params()
            self._configure_pipeline(pipeline_config, nanotel_params,
                                     run_filtration, run_mapping, run_methylation, alignment_reference_verified)
            self._run_pipeline(pipeline_config)
            # Capture counts before Summary export removes CSV intermediates.
            stats = self._collect_statistics()
            workbook_path = None  # The application publishes reports after scientific success.
            result = self._successful_result(stats, workbook_path)
            self.log_complete(result)
            return result
        except WorkflowCancelled:
            raise
        except Exception as exc:
            return self._execution_failure(exc)

    def _validation_failure(self) -> ProcessorResult:
        """Describe the failed prerequisite phase for application-level recovery."""
        result = ProcessorResult(success=False,
            error='Post-analysis prerequisite validation failed', statistics={'failure_phase': 'validation'})
        self.log_complete(result)
        return result

    def _base_pipeline_config(self) -> Dict:
        """Generate trial paths and identify the selected organism and reference."""
        config_mgr = self.context.config_manager
        pipeline_config = self.context.path_manager.generate_post_analysis_config()
        reference_key = config_mgr.get_current_organism()
        pipeline_config['organism'] = reference_key
        pipeline_config['reference_name'] = config_mgr.config['paths'].get(
            'reference_names', {}).get(reference_key, reference_key)
        return pipeline_config

    def _configure_pipeline(self, pipeline_config, nanotel_params,
                            run_filtration, run_mapping, run_methylation, alignment_reference_verified=None) -> None:
        """Merge saved parameters and explicit stage requests into the trial config."""
        config_mgr = self.context.config_manager
        pipeline_config['nanotel_analysis'].update(nanotel_params)
        # Refiltering needs no per-barcode CSV directories, even for full reports.
        pipeline_config['nanotel_analysis']['flat_output'] = (
            self.reports_dir / 'post_analysis_source.json').is_file()
        post_analysis_params = config_mgr.get_post_analysis_params()
        mapping_params = config_mgr.get_mapping_analysis_params()
        methylation_params = config_mgr.get_methylation_analysis_params()
        pipeline_config['run_nanotel_analysis'] = (
            post_analysis_params.get('run_nanotel_analysis', True) and run_filtration)
        # An explicit mapping request takes precedence over saved defaults.
        pipeline_config['run_mapping_analysis'] = bool(run_mapping)
        pipeline_config['run_methylation_analysis'] = (
            post_analysis_params.get('run_methylation_analysis', True) and run_methylation)
        pipeline_config['stop_on_error'] = post_analysis_params.get('stop_on_error', True)
        pipeline_config['mapping_analysis'].update(mapping_params)
        if alignment_reference_verified is not None:
            pipeline_config['mapping_analysis']['reference_verified'] = alignment_reference_verified
        if pipeline_config['mapping_analysis'].get('reference_verified') is False:
            # Existing BAM coordinates remain valid without the selected FASTA.
            # Do not feed an unrelated FASTA to Modkit or genomic annotations.
            pipeline_config['mapping_analysis']['reference_path'] = None
        elif run_mapping or pipeline_config['run_methylation_analysis']:
            # Retain the alignment reference for genomic report coordinates and Modkit.
            pipeline_config['mapping_analysis']['reference_path'] = config_mgr.get_reference_path(
                pipeline_config['organism'])
        if run_mapping:
            # Native JSON and saved workbook facts retain detector orientation;
            # SAM strand is not a substitute for the original analysis setting.
            from telotale.storage.analysis_metadata import analysis_rows
            pipeline_config['mapping_analysis']['read_orientations'] = {
                row['Barcode']: row['Value']
                for row, _, _ in analysis_rows(self.context.path_manager.get_results_dir_path())
                if row['Source field'] == 'analyzed_read_reverse_complemented'
                and type(row['Value']) is bool
            }
        pipeline_config['methylation_analysis'].update(methylation_params)

    def _run_pipeline(self, pipeline_config) -> None:
        """Save the configuration and run Python post-analysis with streamed logs."""
        config_path = self.reports_dir / PIPELINE_CONFIG_NAME
        config_path.parent.mkdir(parents=True, exist_ok=True)
        with config_path.open('w') as stream:
            json.dump(pipeline_config, stream, indent=2)
        enabled_steps = [label for flag, label in (
            ('run_nanotel_analysis', 'filtering'),
            ('run_mapping_analysis', 'mapping'),
            ('run_methylation_analysis', 'methylation')) if pipeline_config[flag]]
        self.context.logger.info(f"Post-analysis steps: {', '.join(enabled_steps) or 'none'}")
        self.context.logger.info("Running post-analysis pipeline")
        trial_name = self.context.path_manager.trial_name
        self.context.logger.info("Post-analysis engine: Python port", gui_visible=False)
        launcher = [sys.executable, '-u', '-m', 'telotale.analysis.post_analysis']
        # Resolve the Python package from the project root.
        from telotale.infrastructure.resources import package_root
        working_directory = package_root()
        command = format_command(launcher + [str(config_path), str(trial_name)])
        self.context.logger.info(f"Command: {command}", gui_visible=False)
        self.context.command_executor.execute(command, cwd=working_directory, stream_output=True, event_protocol=True)


    def _successful_result(self, stats, workbook_path) -> ProcessorResult:
        """Expose the same output paths for full and Summary post-analysis."""
        return ProcessorResult(
            success=True,
            output_paths={
                'post_analysis_dir': self.post_analysis_dir,
                'reports_dir': self.reports_dir,
                'nanotel_filtered': workbook_path or self.nanotel_output_dir,
                'mapping_output': self.mapping_output_dir,
                'methylation_output': self.methylation_output_dir,
                'nanotel_summary_workbook': workbook_path,
            },
            statistics=stats,
        )

    def _execution_failure(self, error) -> ProcessorResult:
        """Return a scientific failure without attempting presentation work."""
        error_message = f'Post-analysis failed: {error}'
        self.context.logger.error(error_message)
        result = ProcessorResult(success=False, error=error_message,
                                 statistics={'failure_phase': 'execution'})
        self.log_complete(result)
        return result


    def _validate_nanotel_summaries(self) -> bool:
        """Validate that NanoTel summary.csv files exist (for filtration).

        Returns:
            True if valid, False otherwise

        Inputs:
            None; uses instance state.
        """
        nanotel_dir = self.nanotel_output_dir

        # A completed Summary run can archive every native CSV and remove the
        # now-empty nanotel folder. Discover its logical sources in the archive
        # before rejecting the input; the physical directory is not required.
        # Full runs store summaries inside barcode directories; Summary runs
        # store the same barcode-named files directly in the NanoTel directory.
        from telotale.storage.discovery import source_files
        summary_files = [
            path
            for path in source_files(nanotel_dir, "*_summary.csv")
            if path.is_file()
            and "filtered_" not in path.name.lower()
            and "statistics" not in path.name.lower()
        ]
        found_barcodes = {
            barcode
            for path in summary_files
            if (barcode := barcode_from_summary_filename(path.name)) is not None
        }

        if not found_barcodes:
            self.context.logger.error(
                f"No barcode NanoTel summary CSV files found in {nanotel_dir}"
            )
            return False

        self.context.logger.info(
            f"Found NanoTel summaries for {len(found_barcodes)} {'barcode' if len(found_barcodes) == 1 else 'barcodes'}"
        )
        return True


    def _validate_aligned_bams(self) -> bool:
        """Validate that aligned directory has BAM files (for mapping/methylation).

        Returns:
            True if valid, False otherwise

        Inputs:
            None; uses instance state.
        """
        aligned_dir = self.context.path_manager.get_aligned_dir_path()

        if not aligned_dir.exists():
            self.context.logger.error(
                f"Aligned directory not found: {aligned_dir}\n"
                "Run alignment first to generate BAM files."
            )
            return False

        # Find BAM files
        bam_files = list(aligned_dir.rglob("*.bam"))
        if not bam_files:
            self.context.logger.error(
                f"No BAM files found in {aligned_dir}\n"
                "Ensure alignment completed successfully."
            )
            return False

        self.context.logger.info(f"Found {len(bam_files)} BAM files for mapping/methylation analysis")
        return True

    def _check_bam_methylation(self, read_limit: int = 1000) -> bool:
        """Check if BAM files contain methylation data.

        Returns:
            True if methylation data found, False otherwise

        Args:
            read_limit: int; maximum number of reads to inspect. Default: 1000.
        """
        aligned_dir = self.context.path_manager.get_aligned_dir_path()
        bam_files = list(aligned_dir.rglob("*.bam"))

        if not bam_files:
            return False

        # Check first few BAM files for methylation tags
        check_count = min(3, len(bam_files))
        has_methylation = False

        for bam in bam_files[:check_count]:
            try:
                count = self._count_methylation_tags(bam, limit=read_limit)

                if count > 0:
                    has_methylation = True
                    break

            except WorkflowCancelled:
                raise
            except Exception as e:
                self.context.logger.warning(f"Could not check methylation in {bam}: {e}")
                continue

        if not has_methylation:
            self.context.logger.warning(
                f"No methylation data found in the first {read_limit} reads of sampled BAM files.\n"
                "BAMs must be basecalled with --modified-bases flag.\n"
                "Methylation analysis may fail or produce empty results."
            )
            # Return True anyway - let post-analysis handle this
            return True

        self.context.logger.info("OK Methylation data detected in BAM files", gui_visible=False)
        return True

    def _count_methylation_tags(self, bam: Path, limit: int = 100) -> int:
        """Count reads with modified-base tags using samtools.

        Args:
            bam: Path; bAM path inspected for tags or alignments.
            limit: int; maximum number of inspected records. Default: 100.

        Returns:
            int: Integer value.
        """
        command = ["samtools", "view", str(bam)]
        count = 0
        checked = 0
        with self.context.command_executor.managed_process(
                command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
            for line in process.stdout or []:
                checked += 1
                if "\tMM:Z:" in line or "\tMm:Z:" in line or "\tML:B:" in line:
                    count += 1
                if checked >= limit:
                    break

        self.context.command_executor.check_cancelled()
        return count

    def _collect_statistics(self) -> Dict:
        """Collect statistics about the post-analysis outputs.

        Returns:
            Dictionary of statistics

        Inputs:
            None; uses instance state.
        """
        stats = {}

        # Count filtered summaries in nanotel_output
        if self.nanotel_output_dir.exists():
            from telotale.storage.discovery import source_files
            filtered_files = list(source_files(self.nanotel_output_dir, "*filtered*.csv"))
            stats['nanotel_filtered_files'] = len(filtered_files)

        # Count output files in post-analysis subdirectories
        if self.mapping_output_dir.exists():
            mapping_files = list(self.mapping_output_dir.rglob("*.*"))
            stats['mapping_output_files'] = len(mapping_files)

        if self.methylation_output_dir.exists():
            methylation_files = list(self.methylation_output_dir.rglob("*.*"))
            stats['methylation_output_files'] = len(methylation_files)

        return stats

    def get_output_paths(self) -> Dict[str, Path]:
        """Get the expected output paths for this processor.

        Returns:
            Dictionary with output directory paths

        Inputs:
            None; uses instance state.
        """
        return {
            'post_analysis_dir': self.post_analysis_dir,
            'reports_dir': self.reports_dir,
            'nanotel_filtered': self.nanotel_output_dir,  # Filtered summaries here
            'mapping_output': self.mapping_output_dir,
            'methylation_output': self.methylation_output_dir
        }
