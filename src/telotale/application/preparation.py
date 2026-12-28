"""Owned, toolkit-independent preparation of GUI inputs before unified execution."""
from dataclasses import dataclass, replace
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import traceback
import zipfile

from telotale.application.models import RunRequest, RunMode
from telotale.contracts.analysis_settings import validate_nanotel_settings
from telotale.application.validation import validate_mode_inputs, validate_input_directories
from telotale.analysis.inputs.trimming import detect_trim_status
from telotale.storage.bam_inspection import inspect_bam_directory
from telotale.infrastructure.external_tools.probes import MissingToolError
from telotale.infrastructure.external_tools.commands import CommandExecutor
from telotale.infrastructure.logging.logger import WorkflowLogger
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.workflow.stages.project_sources import ProjectSources


@dataclass(frozen=True)
class PreparationRequest:
    """A snapshot of paths/options; no widgets or live GUI configuration are shared."""
    purpose: str
    inputs: tuple
    workflows: frozenset = frozenset()
    run_request: RunRequest = None
    timeout: float = 120

    def __post_init__(self):
        object.__setattr__(self, 'inputs', tuple((str(key), str(value)) for key, value in self.inputs))
        object.__setattr__(self, 'workflows', frozenset(self.workflows))
        if self.run_request is not None:
            object.__setattr__(self, 'run_request', replace(self.run_request))


@dataclass(frozen=True)
class PreparedInputs:
    """Newly owned results transferred to the GUI after the worker finishes."""
    project: object = None
    bam: dict = None
    trim_status: str = None
    trim_note: str = ''
    warnings: tuple = ()


@dataclass(frozen=True)
class PreparationFailure:
    category: str
    message: str
    details: str = ''
    log_path: str = ''


def preparation_failure(error):
    """Preserve actionable error context without converting failures to a guess."""
    category = ('missing_tool' if isinstance(error, MissingToolError) else
                'timeout' if isinstance(error, TimeoutError) else
                'unreadable_input' if isinstance(error, PermissionError) else
                'invalid_input' if isinstance(error, (ValueError, FileNotFoundError, zipfile.BadZipFile)) else
                'tool_failure' if isinstance(error, subprocess.SubprocessError) else
                'unreadable_input' if isinstance(error, OSError) else 'unexpected')
    return PreparationFailure(category, str(error) or type(error).__name__,
        ''.join(traceback.format_exception(type(error), error, error.__traceback__)),
        str(getattr(error, 'preparation_log_path', '')))


def prepare_inputs(request, *, stop_cb=None, progress=None):
    """Perform expensive inspection with cancellation; never invoke the workflow."""
    progress = progress or (lambda message: None)
    deadline = time.monotonic() + request.timeout
    def check():
        if stop_cb is not None and stop_cb():
            raise WorkflowCancelled()
        if time.monotonic() >= deadline:
            raise TimeoutError('Input preparation timed out; check the input location and try again.')
    check()
    inputs = dict(request.inputs)
    if request.purpose == 'project':
        progress('Loading project...')
        source = ProjectSources.inspect(inputs['project'], check_cancelled=check)
        validate_nanotel_settings(source.params)
        check()
        return PreparedInputs(project=source)
    errors = validate_mode_inputs(inputs, request.workflows, check_files=False)
    if errors:
        raise ValueError('\n'.join(errors))
    check()
    source = None
    if inputs.get('project'):
        progress('Loading project...')
        source = ProjectSources.inspect(inputs['project'], check_cancelled=check)
        validate_nanotel_settings(source.params)
    else:
        progress('Checking input files...')
        errors = validate_input_directories(inputs.get('pod5'), inputs.get('fastq'),
                                           inputs.get('bam'), check_cancelled=check, raise_io_errors=True)
        if errors:
            raise ValueError('\n'.join(errors))
    run_request = request.run_request
    warnings, bam, trim, note = [], None, None, ''
    logger = None
    executor = None
    try:
        if inputs.get('bam') and run_request.do_nanotel:
            if not shutil.which('samtools'):
                raise MissingToolError('samtools is required to inspect BAM input; install it or add it to PATH.')
            directory = Path(tempfile.mkdtemp(prefix='telotale-preparation-'))
            logger = WorkflowLogger(directory / 'preparation.log', log_level='ERROR', log_callback=lambda line: None)
            executor = CommandExecutor(logger)
            executor.stop_callback = lambda: (check() or False)
            progress('Inspecting BAM metadata...')
            bam = inspect_bam_directory(inputs['bam'], executor=executor, check_cancelled=check)
            warnings.extend(bam['errors'])
            if bam['errors'] and bam['is_aligned'] is None and bam['has_modifications'] is None:
                raise ValueError('BAM metadata could not be read:\n' + '\n'.join(bam['errors']))
        check()
        if run_request.mode != RunMode.REPORTS and not inputs.get('pod5') and (
                run_request.do_nanotel or run_request.mode == RunMode.REFILTER):
            if source is not None:
                saved = source.params.get('input_trim_status')
                trim = saved if saved in ('trimmed', 'untrimmed') else None
            else:
                progress('Detecting trimming status...')
                detection = detect_trim_status(inputs.get('bam') or inputs.get('fastq'),
                    executor=executor, check_cancelled=check, warning=warnings.append)
                trim, note = detection.status, detection.message
        check()
        progress('Preparing analysis...')
        return PreparedInputs(source, bam, trim, note, tuple(warnings))
    except BaseException as error:
        if logger is not None:
            error.preparation_log_path = logger.log_file_path
        raise
    finally:
        if logger is not None:
            logger.close()
