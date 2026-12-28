"""Immutable execution intent and inspected facts; independent of interface adapters."""
from __future__ import annotations
from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass
from enum import Enum
from types import MappingProxyType


class RunMode(str, Enum):
    NEW = 'new'
    REFILTER = 'refilter'
    REPORTS = 'reports'

    @classmethod
    def _missing_(cls, value):
        if isinstance(value, str) and value.lower() in {'reanalyze', 'reanalyse', 'reanalysis'}:
            raise ValueError('Reanalyze is no longer supported. Choose new, refilter or reports explicitly.')
        return None


class RunOperation(str, Enum):
    """AUTOMATIC is retained only for legacy keyword construction."""
    AUTOMATIC = 'automatic'
    POD5 = 'pod5'
    BASECALL = 'basecall'
    READS = 'reads'
    DETECTION = 'detection'
    ALIGNMENT = 'alignment'
    POST_ANALYSIS = 'post_analysis'


class OutputPolicy(str, Enum):
    TIMESTAMPED = 'timestamped'
    NAMED = 'named'
    UNIQUE = 'unique'


class ReportMode(str, Enum):
    INHERIT = 'inherit'
    FULL = 'full'
    SUMMARY = 'summary'


def _freeze(value):
    if isinstance(value, Mapping):
        return MappingProxyType({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(item) for item in value)
    return deepcopy(value)


def _thaw(value):
    if isinstance(value, Mapping):
        return {key: _thaw(item) for key, item in value.items()}
    if isinstance(value, tuple):
        return [_thaw(item) for item in value]
    return deepcopy(value)


@dataclass(frozen=True)
class ConfigurationSnapshot:
    """Read-only JSON configuration; execution receives its own mutable copy."""
    values: Mapping

    def __post_init__(self):
        object.__setattr__(self, 'values', _freeze(self.values))

    def mutable_copy(self):
        return _thaw(self.values)


@dataclass(frozen=True)
class RunInputs:
    """A new input or saved source; kind distinguishes BAM inspection from reads."""
    path: str = ''
    kind: str = 'reads'

    def __post_init__(self):
        if self.kind not in {'pod5', 'reads', 'bam', 'project'}:
            raise ValueError('Unknown input kind: ' + self.kind)
        object.__setattr__(self, 'path', str(self.path or ''))


@dataclass(frozen=True)
class InputState:
    """Facts established by inspection or an explicit trimming declaration."""
    trim_status: str = 'auto'
    bam_is_aligned: bool | None = None
    bam_has_modifications: bool | None = None

    def __post_init__(self):
        if self.trim_status not in {'auto', '', 'trimmed', 'untrimmed'}:
            raise ValueError('Unknown input trimming state: ' + self.trim_status)


@dataclass(frozen=True)
class RunOutput:
    directory: str = ''
    trial_name: str | None = None
    policy: OutputPolicy = OutputPolicy.TIMESTAMPED

    def __post_init__(self):
        object.__setattr__(self, 'policy', OutputPolicy(self.policy))


@dataclass(frozen=True)
class StageSelection:
    """Requested stages; dependencies are resolved once by application planning."""
    mapping: bool = False
    methylation: bool = False
    align_during_basecalling: bool = False
    filtration: bool = True


@dataclass(frozen=True)
class FilteringOptions:
    """None inherits configuration. Zero is an explicit value, never absence."""
    min_read_length: int | None = None
    max_telomere_start: int | None = None
    density_threshold: float | None = None
    short_telomere_threshold_bp: int | None = None
    adjust_start_for_trimming: bool = True

    def __post_init__(self):
        for name in ('min_read_length', 'max_telomere_start', 'short_telomere_threshold_bp'):
            value = getattr(self, name)
            if isinstance(value, str):
                object.__setattr__(self, name, int(value))
        if isinstance(self.density_threshold, str):
            object.__setattr__(self, 'density_threshold', float(self.density_threshold))

    def overrides(self):
        return {name: getattr(self, name) for name in (
            'min_read_length', 'max_telomere_start', 'density_threshold',
            'short_telomere_threshold_bp') if getattr(self, name) is not None}


@dataclass(frozen=True)
class DetectionOptions:
    """Explicit detection choices; absence of this group inherits saved choices."""
    methylation_type: str = 'None'
    tvr_mode: str = 'None'
    tvr_manual: str = ''
    allow_mismatch: bool = False

    def __post_init__(self):
        if isinstance(self.tvr_mode, (set, list, tuple)):
            object.__setattr__(self, 'tvr_mode', tuple(self.tvr_mode))
