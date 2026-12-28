"""Assemble publication markup and source manifests; storage only writes bytes."""
from html import escape
from pathlib import Path
from urllib.parse import quote
import json
from dataclasses import asdict
import os
from telotale.storage.layout import atomic_text


SAVED_REPORTS_MARKER = '<!--nanotel-saved-reports-->'

def report_index(root, *, relative_to=None):
    """Link existing per-barcode reports without copying or moving source data.

    Args:
        root: Root directory or root data object for this operation.
        relative_to: Directory containing the dashboard; defaults to root.

    Returns:
        HTML linking the saved human-facing barcode reports.
    """
    root = Path(root).resolve()
    scope = root.parent if root.name == 'nanotel' else root
    link_base = Path(relative_to).resolve() if relative_to is not None else root
    sections = []
    from telotale.storage.discovery import barcode_directories
    for folder in barcode_directories(root):
        if not folder.is_dir() or not folder.resolve().is_relative_to(scope):
            continue
        links = []
        # Only human-facing reports belong in the index; intermediate density,
        # motif and coverage exports remain under each barcode/report_details.
        for path in sorted([*folder.glob('*'), *folder.glob('plots/*'), *folder.glob('summaries/*')]):
            if not path.is_file() or not path.resolve().is_relative_to(scope):
                continue
            if path.suffix.lower() not in ('.html', '.png', '.txt', '.xlsx'):
                continue
            if path.name.endswith(('_reads_ids.txt', '_results.txt')) or '_telomere_' in path.name:
                continue
            url = quote(Path(os.path.relpath(path, link_base)).as_posix(), safe='/')
            links.append(f'<li><a href="{url}">{escape(path.relative_to(folder).as_posix())}</a></li>')
        if links:
            sections.append(f'<section><h2>{escape(folder.name)}</h2><ul>{"".join(links)}</ul></section>')
    if not sections:
        return ''
    return ('<details class="note saved-barcode-reports"><summary>Saved barcode reports</summary>'
            + ''.join(sections) + '</details>')

def prepare_run_report(root, run, page, *, output_directory=None):
    """Prepare a self-contained dashboard document without writing or removing files.

    Args:
        root: Root directory or root data object for this operation.
        run: Imported run model containing barcodes, reads and source evidence.
        page: Rendered HTML document.
        output_directory: Final report location; defaults to root for standalone callers.

    Returns:
        Destination path and complete HTML document ready for atomic publication.
    """
    root = Path(root).resolve()
    from telotale.storage.output_paths import dashboard_filename
    output = Path(output_directory) if output_directory is not None else root
    destination = output / dashboard_filename(run.label)
    # Raw per-window/per-hit tracks already live in scientific exports. Duplicating
    # them here can make the HTML gigabytes large, even though charts use aggregates.
    manifest = dict(schema_version=run.schema_version, run_id=run.id,
                    sources=[asdict(source) for source in run.sources],
                    barcodes=[dict(id=b.id, label=b.label) for b in run.barcodes])
    snapshot = json.dumps(manifest, ensure_ascii=True).replace('<', '\\u003c')
    saved_reports = report_index(root, relative_to=destination.parent)
    if SAVED_REPORTS_MARKER in page:
        page = page.replace(SAVED_REPORTS_MARKER, saved_reports, 1)
        saved_reports = ''
    # Export scripts contain HTML templates with their own </body> strings.
    # Insert only at the document's final closing body, never inside templates.
    before, closing, after = page.rpartition('</body>')
    if not closing:
        raise ValueError('Dashboard document has no closing body tag')
    page = (before + saved_reports + '<script type="application/json" id="source-data">'
            + snapshot + '</script>' + closing + after)
    return destination, page

def write_run_reports(root, run, page):
    """Save a dashboard atomically; source cleanup belongs to the workflow."""
    destination, document = prepare_run_report(root, run, page)
    atomic_text(destination, document)
    return destination
