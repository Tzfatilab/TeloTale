"""Stable public entry point composing dashboard rendering and publication."""
from telotale.reports.overview.dashboard import generate_report, render_screen, main
from telotale.reports.publication import publish_run_report


def generate_run_report(results, nanotel_directory, progress=None):
    """Publish a completed run through the report service."""
    return publish_run_report(results, nanotel_directory, progress=progress)


__all__ = ['generate_report', 'generate_run_report', 'render_screen', 'main']

if __name__ == '__main__':
    main()
