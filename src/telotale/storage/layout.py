"""Organize generated files and atomically persist text without rendering HTML."""
from pathlib import Path
import os
import tempfile
import re


def atomic_text(path, text, check_cancelled=None):
    """Replace a generated file only after its full content is written.

    Args:
        path: File or directory path.
        text: Text to parse, display or write.

    Returns:
        None.
    """
    check = check_cancelled or (lambda: None)
    check()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=path.name+'.', suffix='.tmp', dir=path.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            if check_cancelled is None:
                stream.write(text)
            else:
                for offset in range(0, len(text), 1024 * 1024):
                    check()
                    stream.write(text[offset:offset + 1024 * 1024])
        check()
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def organize_supporting_data(root):
    """Move native barcode data beneath one folder without merging or overwriting."""
    root = Path(root).resolve()
    destination = root.parent / 'supporting_data'
    if destination.is_symlink() or (destination.exists() and not destination.is_dir()):
        raise ValueError('Invalid supporting-data directory')
    moves = []
    for folder in root.glob('barcode*'):
        if not folder.is_dir() or not re.fullmatch(r'barcode\d+', folder.name, re.I):
            continue
        target = destination / folder.name
        if (folder.is_symlink() or not folder.resolve().is_relative_to(root)
                or not target.resolve().is_relative_to(root.parent)):
            raise ValueError('Barcode data path leaves the NanoTel directory')
        if target.exists():
            raise FileExistsError(f'Supporting data already exists: {target}')
        moves.append((folder, target))
    if moves:
        destination.mkdir(exist_ok=True)
        for folder, target in moves:
            folder.rename(target)


def organize_barcode_reports(root):
    """Move human-facing reports into subfolders; keep pipeline inputs in place.

    Preflight all paths and conflicts before moving anything. Existing identical
    copies can be consolidated; differing files are never silently overwritten.
    Plot HTML and its companion JSON/PNG stay together for relative links.

    Args:
        root: Root directory or root data object for this operation.

    Returns:
        None.
    """
    root = Path(root).resolve()
    moves = []
    from telotale.storage.discovery import barcode_directories
    for folder in barcode_directories(root):
        if not folder.is_dir() or not re.fullmatch(r'barcode\d+', folder.name, re.I):
            continue
        for source in [*folder.iterdir(), *folder.glob('plots/*.plotly.json'), *folder.glob('summaries/*_results.txt')]:
            if not source.is_file():
                continue
            name = source.name
            category = ('report_details' if name.startswith(folder.name + '_telomere_') and name.endswith('.plotly.json') else 'plots' if name.startswith(folder.name + '_telomere_') and
                        (source.suffix.lower() in ('.html', '.png') or name.endswith('.plotly.json'))
                        else '' if name == folder.name + '_results.txt' else None)
            if category is None or (category == '' and source.parent == folder):
                continue
            target = folder / category / name
            if not source.resolve().is_relative_to(root) or not target.resolve().is_relative_to(root):
                raise ValueError('Report path leaves NanoTel directory')
            if target.exists() and (not target.is_file() or source.read_bytes() != target.read_bytes()):
                raise FileExistsError(f'Conflicting report already exists: {target}')
            moves.append((source, target))
    for source, target in moves:
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            source.unlink()  # Identical bytes verified above; keep one source.
        else:
            source.rename(target)
