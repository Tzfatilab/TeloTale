"""Cooperative cancellation, distinct from a failed analysis."""


class WorkflowCancelled(RuntimeError):
    def __init__(self):
        """Initialize the instance and its dependencies.

        Inputs:
            None; uses instance state.

        Returns:
            None; initializes the instance.
        """
        super().__init__("Cancelled by user")


class CancellableWriter:
    """Check cooperative cancellation during writes to a temporary output file."""
    def __init__(self, stream, check_cancelled):
        self.stream = stream
        self.check_cancelled = check_cancelled

    def write(self, data):
        self.check_cancelled()
        return self.stream.write(data)

    def __getattr__(self, name):
        return getattr(self.stream, name)


def cancellable_items(items, check_cancelled=None, every=256):
    """Iterate unchanged values with bounded cooperative checks, without events.

    Callers keep ownership of their iterable/resources. With no callback the
    existing iterator is delegated directly, retaining default caller behavior.
    """
    if check_cancelled is None:
        yield from items
        return
    for index, item in enumerate(items):
        if index % every == 0:
            check_cancelled()
        yield item
    check_cancelled()
