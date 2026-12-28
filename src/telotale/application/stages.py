"""Compatible stage API; shared stage contracts are independent of application services."""
from telotale.contracts.stages import (
    ProcessorResult,
    WorkflowContext,
    ProcessorBase,
)

__all__ = ['ProcessorResult', 'WorkflowContext', 'ProcessorBase']
