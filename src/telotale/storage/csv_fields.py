"""CSV parser capacity for large scientific sequence and annotation fields."""
import csv


# Fits a signed 32-bit C long on Windows as well as Linux/macOS Python builds.
_LARGE_FIELD_LIMIT = (1 << 31) - 1


def ensure_large_csv_fields() -> None:
    """Allow large fields without truncation or preallocating a matching buffer.

    Python's CSV limit is process-wide. Raise it only when necessary and never
    restore a smaller value that could interrupt another reader in this process.
    Files continue to be consumed one record at a time by their existing readers.
    """
    if csv.field_size_limit() < _LARGE_FIELD_LIMIT:
        csv.field_size_limit(_LARGE_FIELD_LIMIT)
