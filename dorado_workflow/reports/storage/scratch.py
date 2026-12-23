"""Keep report scratch data on the run's disk, independent of system TMPDIR."""
from pathlib import Path


def report_scratch_directory(results):
    """Return a run-owned directory for spill files and streaming worksheet XML."""
    results = Path(results).resolve()
    run = results.parent if results.name == 'results' else results
    directory = run / 'processing' / 'report_temp'
    directory.mkdir(parents=True, exist_ok=True)
    return directory
