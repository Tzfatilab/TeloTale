"""Compatible workbook I/O API; serialization and scratch ownership live in storage."""
from telotale.storage.workbooks import (
    save_cancellable,
    close_streaming_workbook,
    configure_sheet_scratch,
)

__all__ = ['save_cancellable', 'close_streaming_workbook', 'configure_sheet_scratch']
