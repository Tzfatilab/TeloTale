"""Stage a Summary report set and restore previous reports on interruption."""
import os
from pathlib import Path
import shutil
import tempfile


class SummaryReportFiles:
    """Own temporary outputs/backups on the report disk until the set succeeds.

    Individual replacements are atomic. The report set uses rollback rather than
    claiming a filesystem supports a multi-file atomic rename. A rollback I/O
    failure keeps the previous copies and reports their recovery directory.
    """
    def __init__(self, destination, check_cancelled):
        self.destination = Path(destination).resolve()
        self.check = check_cancelled
        self.changed = []
        self.backups = {}

    def __enter__(self):
        self.check()
        self.destination.mkdir(parents=True, exist_ok=True)
        self.directory = Path(tempfile.mkdtemp(prefix='.summary-report-', dir=self.destination))
        # Cleanup is restricted to the workspace created by this operation.
        if self.directory.resolve().parent != self.destination:
            raise ValueError('Summary workspace escaped its destination')
        return self

    def install(self, names, progress):
        """Back up valid reports, then replace only fully generated staged files."""
        previous = self.directory / 'previous'
        previous.mkdir()
        for name in names:
            if Path(name).name != name:
                raise ValueError('Expected a report filename')
            self.check()
            source = self.directory / name
            if not source.is_file():
                raise FileNotFoundError('Missing staged report: ' + name)
            target = self.destination / name
            if target.is_file():
                backup = previous / name
                with target.open('rb') as src, backup.open('wb') as dst:
                    for block in iter(lambda: src.read(1024 * 1024), b''):
                        self.check()
                        dst.write(block)
                self.backups[name] = backup
        for name in names:
            progress('Summary: publishing ' + name)
            self.check()
            os.replace(self.directory / name, self.destination / name)
            self.changed.append(name)
            self.check()

    def __exit__(self, kind, error, traceback):
        failures = []
        if kind is not None:
            # Restoration must proceed even when the cancellation flag is set.
            for name in reversed(self.changed):
                try:
                    if name in self.backups:
                        os.replace(self.backups[name], self.destination / name)
                    else:
                        (self.destination / name).unlink(missing_ok=True)
                except OSError as failure:
                    failures.append(str(failure))
        if failures:
            raise OSError('Could not restore every prior Summary report. Backups retained in '
                          + str(self.directory) + ': ' + '; '.join(failures)) from error
        shutil.rmtree(self.directory)
        return False
