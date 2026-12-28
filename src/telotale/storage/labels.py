"""Normalize barcode identities consistently across scientific and report sources."""
import re
from typing import Optional

def barcode_from_summary_filename(filename: str) -> Optional[str]:
    """Return a normalized barcode from a CSV filename, or None if absent.

    Args:
        filename: str; source filename used to extract a barcode label.

    Returns:
        Normalized barcode label, or None for an unrecognized filename.
    """
    match = re.search(r"barcode\s*0*(\d+)", filename, re.IGNORECASE)
    if not match:
        match = re.search(r"(?:^|[_-])bc\s*0*(\d+)", filename, re.IGNORECASE)
    return f"barcode{int(match.group(1)):02d}" if match else None
