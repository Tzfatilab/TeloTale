"""One execution contract for desktop, CLI and Python integrations."""
from __future__ import annotations
from dataclasses import dataclass, field
from enum import Enum
from types import MappingProxyType
from typing import Optional
from telotale.application.run_options import (
    RunMode, RunOperation, RunInputs, RunOutput, InputState, StageSelection,
    FilteringOptions, DetectionOptions, ConfigurationSnapshot, ReportMode)
from telotale.application.legacy_requests import legacy_options


@dataclass(frozen=True, init=False)
class RunRequest:
    """Immutable intent, configuration and separately grouped inspected facts.

    None detection overrides inherit configuration. No field describes whether
    the caller is GUI or CLI. Legacy flat keywords remain accepted at this
    construction boundary. Canonical groups own the state; derived legacy views
    never store competing values.
    """
    mode: RunMode = RunMode.NEW
    operation: RunOperation = RunOperation.AUTOMATIC
    inputs: RunInputs = field(default_factory=RunInputs)
    output: RunOutput = field(default_factory=RunOutput)
    organism: str = ''
    configuration: Optional[ConfigurationSnapshot] = None
    stages: StageSelection = field(default_factory=StageSelection)
    filtering: FilteringOptions = field(default_factory=FilteringOptions)
    detection: Optional[DetectionOptions] = None
    reports: ReportMode = ReportMode.INHERIT
    state: InputState = field(default_factory=InputState)

    def __init__(self, *, mode=RunMode.NEW, operation=RunOperation.AUTOMATIC,
                 inputs=None, output=None, organism='', configuration=None,
                 stages=None, filtering=None, detection=None, reports=ReportMode.INHERIT,
                 state=None, **legacy):
        mode, operation = RunMode(mode), RunOperation(operation)
        values = dict(mode=mode, operation=operation, inputs=RunInputs() if inputs is None else inputs,
            output=RunOutput() if output is None else output, organism=organism, configuration=configuration,
            stages=StageSelection() if stages is None else stages, filtering=FilteringOptions() if filtering is None else filtering,
            detection=detection, reports=ReportMode(reports), state=InputState() if state is None else state)
        if legacy:
            if any(value is not None for value in (inputs, output, configuration, stages, filtering, detection, state)):
                raise TypeError('Use grouped request fields or legacy keywords, not both')
            values.update(legacy_options(dict(legacy, organism=organism), mode=mode, operation=operation))
        if values['configuration'] is not None and not isinstance(values['configuration'], ConfigurationSnapshot):
            values['configuration'] = ConfigurationSnapshot(values['configuration'])
        expected = dict(inputs=RunInputs, output=RunOutput, stages=StageSelection,
                        filtering=FilteringOptions, state=InputState)
        for name, expected_type in expected.items():
            if not isinstance(values[name], expected_type):
                raise TypeError(f'{name} must be {expected_type.__name__}')
        if values['detection'] is not None and not isinstance(values['detection'], DetectionOptions):
            raise TypeError('detection must be DetectionOptions or None')
        for name, value in values.items():
            object.__setattr__(self, name, value)

    @property
    def config_data(self):
        """Legacy mutable-copy view: mutations cannot change this request."""
        return self.configuration.mutable_copy() if self.configuration is not None else None

    @property
    def read_length(self):
        """Legacy text view of the single authoritative minimum-length override."""
        value = self.filtering.min_read_length
        return '' if value is None else str(value)

    @property
    def do_basecalling(self):
        return self.operation in (RunOperation.BASECALL, RunOperation.POD5)

    @property
    def do_nanotel(self):
        return self.operation in (RunOperation.READS, RunOperation.POD5)

    @property
    def run_bam_methylation(self):
        return self.inputs.kind == 'bam' and self.stages.methylation

    @property
    def non_pod5_trim_status(self):
        return self.state.trim_status

    @property
    def bam_is_aligned(self):
        return self.state.bam_is_aligned

    @property
    def bam_has_modifications(self):
        return self.state.bam_has_modifications


class RunStatus(str, Enum):
    COMPLETED = 'completed'
    FAILED = 'failed'
    CANCELLED = 'cancelled'


@dataclass(frozen=True)
class RunResult:
    """Same outcome in every adapter; scientific and report success are separate."""
    exit_code: int
    message: str
    output_paths: dict = field(default_factory=dict)
    reports_succeeded: Optional[bool] = None
    status: Optional[RunStatus] = None
    error_type: str = ''
    error_details: str = ''
    analysis_succeeded: Optional[bool] = None

    def __post_init__(self):
        object.__setattr__(self, 'output_paths', MappingProxyType(dict(self.output_paths)))
        object.__setattr__(self, 'status', RunStatus(self.status) if self.status else
                           RunStatus.COMPLETED if self.exit_code == 0 else RunStatus.FAILED)

    @property
    def success(self) -> bool:
        return self.status == RunStatus.COMPLETED and self.exit_code == 0
