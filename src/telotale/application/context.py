"""Compose configuration, paths, logging and scientific stages for a run."""
from pathlib import Path
from typing import Optional, Callable
from telotale.infrastructure.configuration.config import APP_NAME, ConfigManager
from telotale.infrastructure.system.paths import PathManager
from telotale.analysis.inputs.barcodes import BarcodeManager
from telotale.contracts.stages import WorkflowContext
from telotale.application.lifecycle import register_cleanup
from telotale.infrastructure.logging.logger import WorkflowLogger
from telotale.infrastructure.external_tools.commands import CommandExecutor

def setup_context(
        trial_name: str,
        base_output_dir: Optional[str] = None,
        config_path: Optional[str] = None,
        organism: Optional[str] = None,
        log_callback: Optional[Callable[[str], None]] = None,
        log_level: str = "INFO",
        config_data: Optional[dict] = None,
) -> WorkflowContext:
    """Initialize and setup workflow context with all dependencies.

    Args:
        trial_name: Name of the trial (e.g., "Trial_75")
        base_output_dir: Base output directory (optional)
        config_path: Path to config file (optional, uses default if not provided)
        organism: Optional[str]; organism label selecting reference and analysis defaults. Default: None.
        log_callback: Optional[Callable[[str], None]]; callback receiving workflow log messages. Default: None.
        log_level: str; minimum severity included in logging. Default: 'INFO'.
        config_data: Optional[dict]; configuration snapshot supplied for this run. Default: None.

    Returns:
        WorkflowContext with all initialized dependencies
    """
    # Initialize configuration
    if config_data is not None:
        config = ConfigManager(config_data=config_data)
    elif config_path:
        config = ConfigManager(config_path)
    else:
        config = ConfigManager()

    if organism:
        config.set_organism(organism)

    # Initialize path manager
    path_mgr = PathManager(trial_name, base_output_dir, config_manager=config)

    # Initialize logger
    log_file = path_mgr.get_log_file_path()
    logger = WorkflowLogger(
        log_file,
        log_level=config.get_logging_config().get("log_level", log_level) if config_data is not None else log_level,
        log_callback=log_callback,
    )

    register_cleanup(logger.close)

    logger.info(f"{APP_NAME} v2.0 - Trial: {trial_name}", gui_visible=False)

    # Initialize command executor
    executor = CommandExecutor(logger)

    # Initialize barcode manager
    barcode_mgr = BarcodeManager()

    # Create and return context
    context = WorkflowContext(logger, config, path_mgr, barcode_mgr, executor)

    return context


from datetime import datetime
APP_OUTPUT_FOLDER = APP_NAME

def _setup_pipeline_context(
        *,
        output_dir: str,
        organism: str,
        log,
        do_basecalling: bool,
        do_nanotel: bool,
        bam_path: str,
        nanotel_mapping: bool,
        align_during_basecalling: bool,
        config_data=None,
):
    """Create workflow context in a new timestamped run folder."""
    base_dir = _resolve_base_output_dir(output_dir)
    trial_name = _build_run_folder_name(base_dir)
    context = setup_context(
        trial_name=trial_name,
        base_output_dir=base_dir,
        config_path=None,
        organism=organism,
        log_callback=log,
        config_data=config_data,
    )

    log(f"Results will be saved under: {context.path_manager.get_results_dir_path()}")
    context.path_manager.reset_generated_outputs(
        include_results=True,
        include_basecalling_outputs=do_basecalling,
        include_fastq_outputs=do_basecalling or bool(do_nanotel and bam_path),
        include_aligned_outputs=align_during_basecalling or nanotel_mapping,
        include_mapping_outputs=nanotel_mapping,
    )
    log("Output directories initialized")
    return context


def _build_run_folder_name(base_dir: str) -> str:
    """Return a unique GUI run folder name with a timestamp suffix."""
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    trial_name = f"{APP_OUTPUT_FOLDER}_{timestamp}"
    base_path = Path(base_dir)

    if not (base_path / trial_name).exists():
        return trial_name

    index = 1
    while (base_path / f"{trial_name}_{index:02d}").exists():
        index += 1
    return f"{trial_name}_{index:02d}"


def _resolve_base_output_dir(output_dir: str) -> str:
    """Use the selected directory as the parent of the new timestamped run."""
    return str(Path(output_dir).expanduser())
