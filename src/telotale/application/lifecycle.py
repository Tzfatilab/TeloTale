"""Own resources created during one execution, independently in each thread."""
from contextlib import ExitStack, contextmanager
from contextvars import ContextVar

_active_resources = ContextVar('telotale_run_resources', default=None)


@contextmanager
def execution_scope():
    """Release registered resources after success, failure or cancellation."""
    with ExitStack() as resources:
        token = _active_resources.set(resources)
        try:
            yield
        finally:
            _active_resources.reset(token)


def register_cleanup(callback):
    """Register a resource owned by the public run service, when one is active.

    Standalone context users continue to own their own resource lifetime.
    """
    resources = _active_resources.get()
    if resources is not None:
        resources.callback(callback)
