"""Structured, toolkit-independent notifications for execution clients."""
from __future__ import annotations
from dataclasses import dataclass
from enum import Enum
from typing import Optional


class EventKind(str, Enum):
    STARTED = 'started'
    STAGE = 'stage'
    PROGRESS = 'progress'
    REPORT_READY = 'report_ready'
    COMPLETED = 'completed'
    CANCELLED = 'cancelled'
    FAILED = 'failed'


@dataclass(frozen=True)
class PipelineEvent:
    """A stage notification with optional determinate work counts."""
    kind: EventKind
    stage: str = ''
    message: str = ''
    completed: Optional[int] = None
    total: Optional[int] = None
    path: Optional[str] = None
    unit: str = 'items'

    @property
    def percent(self) -> Optional[int]:
        if self.total is None or self.total <= 0 or self.completed is None:
            return None
        return max(0, min(100, self.completed * 100 // self.total))


EVENT_PREFIX = '@@TELOTALE_EVENT@@'


def encode_event(event: PipelineEvent) -> str:
    """Serialize a notification for a scientific subprocess stdout stream."""
    import json
    from dataclasses import asdict
    return EVENT_PREFIX + json.dumps(asdict(event), ensure_ascii=True, separators=(',', ':'))


def decode_event(line: str):
    """Decode the explicit protocol; ordinary diagnostic text returns None."""
    import json
    if not line.startswith(EVENT_PREFIX):
        return None
    fields = json.loads(line[len(EVENT_PREFIX):])
    if not isinstance(fields, dict) or 'kind' not in fields:
        raise ValueError('Progress event must be an object with a kind')
    for key in ('completed', 'total'):
        value = fields.get(key)
        if value is not None and (type(value) is not int or value < 0):
            raise ValueError(f'{key} must be a nonnegative integer or null')
    for key in ('stage', 'message', 'unit'):
        if key in fields and not isinstance(fields[key], str):
            raise ValueError(f'{key} must be text')
    if fields.get('path') is not None and not isinstance(fields['path'], str):
        raise ValueError('path must be text or null')
    fields['kind'] = EventKind(fields['kind'])
    return PipelineEvent(**fields)


def publish_event(callback, event: PipelineEvent):
    """Forward to a callback or bound logger without depending on either implementation."""
    owner = getattr(callback, '__self__', None)
    sink = getattr(owner, 'event', None) if owner is not None else getattr(callback, 'event', None)
    if sink is not None:
        sink(event)


def emit_subprocess_event(event: PipelineEvent):
    """Send protocol records only when the parent application requested them."""
    import os
    if os.environ.get('TELOTALE_EVENTS') == '1':
        print(encode_event(event), flush=True)
