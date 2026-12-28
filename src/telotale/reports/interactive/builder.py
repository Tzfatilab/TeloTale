"""Compatibility builder using the shared dashboard renderer."""
from pathlib import Path
from contextlib import nullcontext
from telotale.storage.models import validate
from telotale.storage.layout import atomic_text


def build_report(run, destination, results_root=None):
    """Write the current dashboard into a new/empty output directory.

    Uses the same overview, barcode and read renderer as workflow publication.
    Existing output must be an empty directory; rendering never reruns analysis.

    Args:
        run: Imported run model containing barcodes, reads and source evidence.
        destination: Path where the new output is written.
        results_root: Results directory used to resolve saved scientific exports. Default: None.

    Returns:
        Path to the generated HTML entry point.

    Raises:
        FileExistsError: The destination is a file or a nonempty directory.
        ValueError: Imported facts fail model validation.
        TypeError: The model contains values unsupported by the report schema.
        OSError: The destination cannot be created or written.
    """
    from telotale.reports.overview.dashboard import render_screen
    validate(run)
    destination = Path(destination).resolve()
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise FileExistsError('Report destination must be new or empty')
    from telotale.storage.archive import available_details
    # Archived barcode figure specifications are needed while rendering only.
    with available_details(results_root) if results_root is not None else nullcontext():
        page = render_screen(run, results_root=results_root)
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / 'index.html'
    atomic_text(target, page)
    return target
