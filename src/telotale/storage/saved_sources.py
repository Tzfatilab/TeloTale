"""Read immutable per-read exports in their original project without staging copies."""
from telotale.infrastructure.system.cancellation import cancellable_items

import json
import re
from pathlib import Path
import zipfile

from telotale.storage.archive_entries import ArchivedDetail, member_path

MANIFEST = "report_sources.json"


def source_folders(nanotel, *, check_cancelled=None):
    from telotale.storage.discovery import barcode_directories
    local = {}
    for folder in cancellable_items(barcode_directories(nanotel), check_cancelled):
        if not _has_local_details(folder, check_cancelled):
            continue
        previous = local.get(folder.name)
        if previous is not None and previous.resolve() != folder.resolve():
            raise ValueError(f'Duplicate saved detail folders for {folder.name}: {previous}, {folder}')
        local[folder.name] = folder
    from telotale.storage.discovery import source_files
    paths = list(source_files(nanotel, MANIFEST, check_cancelled=check_cancelled))
    if len(paths) > 1:
        raise ValueError('Duplicate saved report source manifests')
    path = paths[0] if paths else Path(nanotel) / MANIFEST
    if path.is_file():
        return dict(_source_folders(path, workbook=False, check_cancelled=check_cancelled)) | local
    # Legacy recalculations kept source references in their unified Excel.
    # Current projects retain the native manifest in source_data.zip instead.
    from telotale.storage.output_paths import report_workbook_candidates
    for book in cancellable_items(report_workbook_candidates(Path(nanotel).parent), check_cancelled):
        if book.is_file():
            references = dict(_source_folders(book, workbook=True, check_cancelled=check_cancelled))
            if references:
                return references | local
    return local


def preserve_workbook_sources(destination, results_root, check_cancelled):
    """Retain legacy source worksheets before replacing them with a presentation workbook.

    Most current reports have no source worksheets and need no backup. Legacy
    workbooks can be the only copy of original measurements or detail references.
    Copy them in bounded chunks and anchor their relative references before the
    final report replaces them. A different existing source backup is never lost.
    """
    from openpyxl import load_workbook
    import filecmp
    import os
    destination = Path(destination)
    if not destination.is_file():
        return
    previous = load_workbook(destination, read_only=True, data_only=True)
    try:
        def contains_original_rows(sheet):
            if sheet.title.startswith('_source_'):
                return True
            if not re.fullmatch(r'barcode[0-9]+', sheet.title):
                return False
            rows = iter(sheet.values)
            try:
                return 'sequence_ID' in next(rows, ())
            finally:
                rows.close()
        legacy = any(contains_original_rows(sheet)
                     for sheet in cancellable_items(previous, check_cancelled))
    finally:
        previous.close()
    if not legacy:
        return
    check_cancelled()
    references = dict(_source_folders(destination, workbook=True, check_cancelled=check_cancelled))
    backup = Path(results_root) / 'reports/post_analysis_sources/nanotel_summary.xlsx'
    backup.parent.mkdir(parents=True, exist_ok=True)
    if backup.exists():
        if not filecmp.cmp(destination, backup, shallow=False):
            raise FileExistsError('A different legacy source workbook is already retained: ' + str(backup))
    else:
        temporary = backup.with_suffix('.tmp.xlsx')
        try:
            with destination.open('rb') as source, temporary.open('wb') as target:
                while True:
                    check_cancelled()
                    block = source.read(1024 * 1024)
                    if not block:
                        break
                    target.write(block)
            check_cancelled()
            os.replace(temporary, backup)
        finally:
            temporary.unlink(missing_ok=True)
    manifest = Path(results_root) / 'nanotel' / MANIFEST
    if references and not manifest.exists():
        from telotale.storage.layout import atomic_text
        atomic_text(manifest, json.dumps({label: str(folder) for label, folder in cancellable_items(references.items(), check_cancelled)}, ensure_ascii=True))


def _has_local_details(folder, check_cancelled=None):
    """Recognize native and legacy layouts without treating placeholders as data."""
    for directory in cancellable_items((folder / 'reads', folder), check_cancelled):
        if any(path.name.endswith(('.fasta', '.fasta.gz')) and path.is_file()
               for path in cancellable_items(directory.glob('*.fasta*'), check_cancelled)):
            return True
    def read_detail(name):
        return re.search(r'(?:^|_)read(?:s|[0-9]+)_.+\.(?:csv(?:\.gz)?|json)$', name, re.I) is not None
    details = folder / 'report_details'
    if details.is_dir() and any(read_detail(path.name) and path.is_file() for path in cancellable_items(details.iterdir(), check_cancelled)):
        return True
    archive = folder / 'report_details.zip'
    if archive.is_file():
        with zipfile.ZipFile(archive) as saved:
            return any(not info.is_dir() and read_detail(info.filename) for info in cancellable_items(saved.infolist(), check_cancelled))
    return False


def _reference(label, folder, base):
    """Validate a stored reference and anchor relative paths to its source file."""
    if (not isinstance(label, str) or not label.strip()
            or not isinstance(folder, str) or not folder.strip() or '\x00' in folder):
        raise ValueError('Invalid saved report source reference')
    from pathlib import PureWindowsPath
    result = Path(folder)
    if not result.is_absolute() and not PureWindowsPath(folder).drive:
        result = (base / result).resolve()
    return label, result


def _source_folders(path, workbook, check_cancelled=None):
    # A render owns its source index. Re-read between builds even when copying
    # a replacement manifest preserved its size and timestamp (common on NAS).
    if not workbook:
        def unique_pairs(pairs):
            result = {}
            for label, folder in cancellable_items(pairs, check_cancelled):
                if label in result:
                    raise ValueError(f'Duplicate saved report source reference: {label}')
                result[label] = folder
            return result
        saved = json.loads(path.read_text(encoding='utf-8-sig'), object_pairs_hook=unique_pairs)
        if not isinstance(saved, dict):
            raise ValueError('Saved report source manifest must be an object')
        return tuple(_reference(label, folder, path.parent) for label, folder in cancellable_items(saved.items(), check_cancelled))
    from openpyxl import load_workbook
    book = load_workbook(path, read_only=True, data_only=True)
    rows = None
    try:
        if check_cancelled is not None:
            check_cancelled()
        if '_source_Report sources' not in book.sheetnames:
            return ()
        rows = iter(book['_source_Report sources'].values)
        if next(rows, ()) != ('Barcode', 'Original detail folder'):
            raise ValueError('Invalid saved report source references')
        saved = {}
        for label, folder in cancellable_items(rows, check_cancelled):
            label, folder = _reference(label, folder, path.parent)
            if label in saved:
                raise ValueError('Duplicate saved report source reference')
            saved[label] = folder
        return tuple(saved.items())
    finally:
        if rows is not None:
            rows.close()
        book.close()


def referenced_details(nanotel, on_missing=None, *, check_cancelled=None):
    """Discover detail exports only; old filtered populations and plots stay excluded."""
    for label, folder in cancellable_items(sorted(source_folders(nanotel, check_cancelled=check_cancelled).items()), check_cancelled):
        if not folder.is_dir():
            message = f'Original NanoTel read details are unavailable: {folder}'
            if on_missing is None:
                raise FileNotFoundError(message)
            on_missing(message + '; optional detailed tracks omitted from Summary report')
            continue
        details = folder / "report_details"
        loose = {p.relative_to(details).as_posix(): p for p in cancellable_items(details.rglob("*"), check_cancelled) if p.is_file()}
        archive = folder / "report_details.zip"
        archived = {}
        if archive.is_file():
            with zipfile.ZipFile(archive) as saved:
                names = saved.namelist()
                if len(names) != len(set(names)):
                    raise ValueError("Duplicate report archive members")
                for info in cancellable_items(saved.infolist(), check_cancelled):
                    member_path(details, info.filename)
                    if not info.is_dir():
                        archived[info.filename] = ArchivedDetail(archive, info.filename)
        archived.update(loose)
        for name, path in cancellable_items(sorted(archived.items()), check_cancelled):
            if "telomere" not in name and not name.endswith(".html"):
                yield label, path
