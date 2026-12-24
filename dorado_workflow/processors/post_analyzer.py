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
from dorado_workflow.reports.exports.workbook import NanoTelWorkbookWriter, barcode_from_summary_filename
from .base import ProcessorBase, ProcessorResult, WorkflowContext
from ..utils.cancellation import WorkflowCancelled
from ..utils.shell_commands import format_command
from ..utils.post_analysis_config import PIPELINE_CONFIG_NAME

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

    @staticmethod
    def choose_engine(nanotel_params: Dict, run_methylation: bool = False) -> tuple:
        """Return the Python post-analysis engine, including methylation.

        Keep the legacy call signature for existing callers and saved profiles.
        NanoTel and post-analysis both use Python for GUI-supported settings.
        """
        return 'python', ''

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
            from ..reports.exports.barcode_summary_pdf import validate_pdf_dependencies
            try:
                validate_pdf_dependencies()
            except RuntimeError as exc:
                self.context.logger.error(str(exc))
                return False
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
                run_methylation: bool = True) -> ProcessorResult:
        """
        Execute the Python post-analysis pipeline.

        Args:
            run_filtration: If True, run NanoTel filtration (needs summary.csv files)
            run_mapping: If True, run mapping analysis (needs BAMs)
            run_methylation: If True, run methylation analysis (needs BAMs with methylation)

        Returns:
            ProcessorResult with success status, output directories, and statistics
        """
        self.log_start()
        # Load this before validation: mapping checks can fail after NanoTel has
        # already produced CSVs that still need to be preserved in the workbook.
        nanotel_params = self.context.config_manager.get_nanotel_params()
        pipeline_config = {}

        self.context.logger.info("Preparing post-analysis...")

        # Validate inputs first
        if not self.validate_inputs(run_filtration, run_mapping, run_methylation):
            if run_filtration and bool(nanotel_params.get("summary_only", False)):
                if run_mapping or run_methylation:
                    # Mapping prerequisites do not affect NanoTel filtration.
                    # Finish that step alone so the workbook has real statistics.
                    filtration_result = self.execute(
                        run_filtration=True,
                        run_mapping=False,
                        run_methylation=False,
                    )
                    if filtration_result.success:
                        self.context.logger.info(
                            "NanoTel Excel summary saved despite mapping "
                            f"validation failure: "
                            f"{filtration_result.get_output('nanotel_summary_workbook')}"
                        )
                else:
                    # Filtration itself could not start; keep raw files for
                    # diagnosis and never label unknown counts as zero.
                    recovery_workbook = self._try_create_summary_workbook_after_failure()
                    if recovery_workbook is not None:
                        self.context.logger.info(
                            "NanoTel Excel summary saved despite post-analysis "
                            f"validation failure: {recovery_workbook}"
                        )
            result = ProcessorResult(
                success=False,
                error="Post-analysis prerequisite validation failed"
            )
            self.log_complete(result)
            return result

        try:
            # Build post-analysis pipeline configuration JSON for this trial
            config_mgr = self.context.config_manager
            path_mgr = self.context.path_manager

            # 1. Base path structure for the post-analysis pipeline (per-trial)
            pipeline_config = path_mgr.generate_post_analysis_config()
            reference_key = config_mgr.get_current_organism()
            pipeline_config['organism'] = reference_key
            pipeline_config['reference_name'] = config_mgr.config['paths'].get('reference_names', {}).get(reference_key, reference_key)

            # 2. Add NanoTel parameters (density thresholds etc.)
            nanotel_params = config_mgr.get_nanotel_params()
            pipeline_config["nanotel_analysis"].update(nanotel_params)
            # Recalculation has one report/workbook; its temporary CSVs need no
            # per-barcode directories, even when the full dashboard is requested.
            pipeline_config["nanotel_analysis"]["flat_output"] = (
                self.reports_dir / "post_analysis_source.json"
            ).is_file()

            # 3. Add mapping / methylation parameters and run flags
            post_analysis_params = config_mgr.get_post_analysis_params()
            mapping_params = config_mgr.get_mapping_analysis_params()
            methylation_params = config_mgr.get_methylation_analysis_params()

            # Top-level run flags: combine config defaults with runtime flags
            pipeline_config["run_nanotel_analysis"] = (
                    post_analysis_params.get("run_nanotel_analysis", True) and run_filtration
            )
            # The workflow's explicit mapping request is authoritative; a saved
            # default must not silently disable a selected GUI/CLI stage.
            pipeline_config["run_mapping_analysis"] = bool(run_mapping)
            pipeline_config["run_methylation_analysis"] = (
                    post_analysis_params.get("run_methylation_analysis", True) and run_methylation
            )
            pipeline_config["stop_on_error"] = post_analysis_params.get("stop_on_error", True)

            # Merge mapping / methylation thresholds into their respective sections
            pipeline_config["mapping_analysis"].update(mapping_params)
            if pipeline_config["run_methylation_analysis"]:
                # Use the selected alignment FASTA, never a separate Modkit preset.
                pipeline_config["mapping_analysis"]["reference_path"] = config_mgr.get_reference_path(reference_key)
            if run_mapping:
                # Recalculate retains detector orientation in the source workbook,
                # while fresh runs still have native analysis JSON. Use the same
                # source-facts reader for both; never infer it from SAM strand.
                from ..reports.storage.analysis_metadata import analysis_rows
                pipeline_config["mapping_analysis"]["read_orientations"] = {
                    row["Barcode"]: row["Value"]
                    for row, _, _ in analysis_rows(path_mgr.get_results_dir_path())
                    if row["Source field"] == "analyzed_read_reverse_complemented"
                    and type(row["Value"]) is bool
                }
            pipeline_config["methylation_analysis"].update(methylation_params)

            # 4. Write JSON config into the trial's reports directory
            config_path = self.reports_dir / PIPELINE_CONFIG_NAME
            config_path.parent.mkdir(parents=True, exist_ok=True)

            with config_path.open("w") as f:
                json.dump(pipeline_config, f, indent=2)

            # 5. Build and run the Python command: pass config file AND trial name
            enabled_steps = []
            if pipeline_config["run_nanotel_analysis"]:
                enabled_steps.append("filtering")
            if pipeline_config["run_mapping_analysis"]:
                enabled_steps.append("mapping")
            if pipeline_config["run_methylation_analysis"]:
                enabled_steps.append("methylation")
            self.context.logger.info(
                f"Post-analysis steps: {', '.join(enabled_steps) or 'none'}"
            )
            self.context.logger.info("Running post-analysis pipeline")
            trial_name = path_mgr.trial_name
            self.context.logger.info("Post-analysis engine: Python port", gui_visible=False)
            launcher = [sys.executable, "-u", "-m", "dorado_workflow.post_analysis"]
            # -m resolves the package from the project root, not the legacy R folder.
            working_directory = Path(__file__).resolve().parents[2]
            command = format_command(launcher + [str(config_path), str(trial_name)])

            self.context.logger.info(f"Command: {command}", gui_visible=False)
            self.context.command_executor.execute(
                command, cwd=working_directory, stream_output=True
            )

            # Capture counts before Summary mode removes its CSV intermediates.
            stats = self._collect_statistics()
            workbook_path = None
            if (
                pipeline_config["run_nanotel_analysis"]
                and bool(nanotel_params.get("summary_only", False))
            ):
                try:
                    workbook_path = self._create_nanotel_summary_workbook(cleanup_sources=True)
                    self.context.logger.info(f"NanoTel Excel summary saved to: {workbook_path}")
                except WorkflowCancelled:
                    raise
                except Exception as exc:
                    # The scientific subprocess already completed successfully.
                    # Preserve its status and native sources for report recovery.
                    import traceback
                    stats['report_export_error'] = str(exc)
                    self.context.logger.error(traceback.format_exc(), gui_visible=False)
                    self.context.logger.warning(f'Summary report export failed after analysis completed: {exc}')

            # Create successful result
            result = ProcessorResult(
                success=True,
                output_paths={
                    'post_analysis_dir': self.post_analysis_dir,
                    'reports_dir': self.reports_dir,
                    'nanotel_filtered': workbook_path or self.nanotel_output_dir,
                    'mapping_output': self.mapping_output_dir,
                    'methylation_output': self.methylation_output_dir,
                    'nanotel_summary_workbook': (
                        workbook_path
                    ),
                },
                statistics=stats
            )

            self.log_complete(result)
            return result

        except WorkflowCancelled:
            raise
        except Exception as e:
            if bool(nanotel_params.get("summary_only", False)):
                recovery_workbook = self._try_create_summary_workbook_after_failure()
                if recovery_workbook is not None:
                    self.context.logger.info(
                        f"NanoTel Excel summary saved before the later failure: "
                        f"{recovery_workbook}"
                    )
            error_msg = f"Post-analysis failed: {str(e)}"
            self.context.logger.error(error_msg)
            result = ProcessorResult(
                success=False,
                error=error_msg
            )
            self.log_complete(result)
            return result


    def _create_nanotel_summary_workbook(self, cleanup_sources: bool = True) -> Path:
        """Save the report atomically, then optionally remove temporary CSVs.

        Returns the workbook path. Recovery after a failed analysis keeps the
        source CSVs by passing ``cleanup_sources=False``.

        Args:
            cleanup_sources: bool; whether redundant source artifacts may be removed after export. Default: True.

        Returns:
            Path to the saved NanoTel summary workbook.
        """
        writer = NanoTelWorkbookWriter(
            self.nanotel_output_dir,
            self.post_analysis_dir,
            self.context.config_manager.get_nanotel_params().get(
                "short_telomere_threshold_bp", 2000
            ),
        )
        from dorado_workflow.reports.interactive.importers import import_results
        # Import current CSV/JSON sources before writing or cleaning the workbook.
        run = import_results(self.context.path_manager.get_results_dir_path(),
                             progress=self.context.logger.info) if cleanup_sources else None
        from dorado_workflow.reports.overview.comparisons import comparison_data
        comparisons = comparison_data(run) if run is not None else None
        workbook_path = writer.write(run=run, comparisons=comparisons,
                                     check_cancelled=self.context.command_executor.check_cancelled,
                                     progress=self.context.logger.info)
        if cleanup_sources:
            # Render while numeric CSV/JSON sources still exist. No read-track
            # generation is requested; cleanup follows both successful saves.
            from dorado_workflow.reports.overview.dashboard import write_summary_dashboard
            from dorado_workflow.reports.shared.report_identity import summary_dashboard_path
            dashboard_path = write_summary_dashboard(
                run, summary_dashboard_path(self.post_analysis_dir), comparisons=comparisons
            )
            from dorado_workflow.operators.report_cleanup import cleanup_legacy_summary_dashboard
            cleanup_legacy_summary_dashboard(dashboard_path)
            self.context.logger.info(f"Summary dashboard saved to: {dashboard_path}")
            self._cleanup_summary_workspace()
        return workbook_path

    def _try_create_summary_workbook_after_failure(self) -> Optional[Path]:
        """Preserve completed NanoTel results when a later analysis step fails.

        Inputs:
            None; uses instance state.

        Returns:
            Recovery workbook path, or None when recovery export fails.
        """
        # Without this file, filtering may have failed. Do not turn unknown
        # results into a workbook that claims every barcode has zero reads.
        if not (self.nanotel_output_dir / "nanotel_summary_statistics.csv").exists():
            return None
        try:
            return self._create_nanotel_summary_workbook(cleanup_sources=False)
        except (OSError, ValueError):
            return None


    def _cleanup_summary_workspace(self) -> None:
        """Archive native numeric sources after the Summary report is safely saved.

        Inputs:
            None; uses instance state.

        Returns:
            None.
        """
        from dorado_workflow.reports.storage.source_archive import pack_sources
        pack_sources(self.context.path_manager.get_results_dir_path(),
                     self.context.command_executor.check_cancelled)
        from dorado_workflow.operators.report_cleanup import cleanup_summary_sequences
        cleanup_summary_sequences(self.nanotel_output_dir,
                                  self.context.command_executor.check_cancelled)
        from dorado_workflow.operators.report_cleanup import cleanup_empty_report_folders
        cleanup_empty_report_folders(self.nanotel_output_dir)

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
        from dorado_workflow.utils.source_discovery import source_files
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
        process = self.context.command_executor.popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        count = 0
        checked = 0
        try:
            for line in process.stdout or []:
                checked += 1
                if "\tMM:Z:" in line or "\tMm:Z:" in line or "\tML:B:" in line:
                    count += 1
                if checked >= limit:
                    break
        finally:
            if process.stdout:
                process.stdout.close()
            if process.stderr:
                process.stderr.close()
            process.terminate()
            process.wait(timeout=5)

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
            from dorado_workflow.utils.source_discovery import source_files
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

    # Compatibility for integrations that accessed the old output attribute.
    r_analysis_dir = property(lambda self: self.post_analysis_dir)
