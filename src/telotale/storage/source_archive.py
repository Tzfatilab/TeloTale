"""Bounded-memory storage for native numeric report sources, outside Excel."""
from pathlib import Path
import hashlib
import os
import re
import zipfile
from telotale.storage.archive_entries import ArchivedSource, archive_members, member_path

ARCHIVE = 'source_data.zip'


def pack_sources(results_root, check_cancelled=None):
    """Publish a verified ZIP before removing byte-identical native intermediates.

    Sequence, alignment and per-read track files have their existing storage;
    this archive contains numeric populations, original figures and metadata.
    """
    from telotale.storage.discovery import source_files
    from telotale.storage.source_schema import table_name
    check_cancelled = check_cancelled or (lambda: None)
    root = Path(results_root).resolve()
    nanotel = root / 'nanotel'
    nanotel.mkdir(parents=True, exist_ok=True)
    destination = root / 'supporting_data' / ARCHIVE
    sources = {}
    for path in source_files(nanotel, check_cancelled=check_cancelled):
        if not isinstance(path, Path):
            continue
        name = path.name
        selected = (bool(table_name(name)) or name == 'report_sources.json'
                    or name == 'nanotel_analysis_report.txt'
                    or bool(re.fullmatch(r'barcode[0-9]+_(analysis\.json|results\.txt)', name))
                    or (name.endswith('.plotly.json') and '_telomere_' in name))
        if selected:
            if path.is_symlink() and not path.resolve().is_file():
                raise ValueError('Unavailable native source: '+str(path))
            sources[path.relative_to(root).as_posix()] = path
    legacy = nanotel / 'supporting_data' / ARCHIVE
    if not sources and not legacy.is_file():
        return destination
    destination.parent.mkdir(parents=True, exist_ok=True)
    legacy_stamp = (legacy.stat().st_mtime_ns, legacy.stat().st_size) if legacy.is_file() else None
    temporary = destination.with_suffix('.partial.zip')
    digests = {}
    def copy(src, dst):
        digest = hashlib.sha256()
        for block in iter(lambda: src.read(1024*1024), b''):
            check_cancelled();dst.write(block);digest.update(block)
        return digest.digest()
    try:
        with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as out:
            archives = [path for path in (destination, legacy) if path.is_file()]
            copied = set()
            for previous_path in archives:
                with zipfile.ZipFile(previous_path) as previous:
                    for info in previous.infolist():
                        member_path(previous_path.parent.parent, info.filename)
                        name = (previous_path.parent.parent / info.filename).relative_to(root).as_posix()
                        if not info.is_dir() and name not in sources and name not in copied:
                            with previous.open(info) as src, out.open(name,'w',force_zip64=True) as dst:
                                digests[name] = copy(src,dst)
                            copied.add(name)
            for name, path in sources.items():
                with path.open('rb') as src, out.open(name,'w',force_zip64=True) as dst:
                    digests[name] = copy(src,dst)
        with zipfile.ZipFile(temporary) as verify:
            for name, expected in digests.items():
                with verify.open(name) as stream:
                    h=hashlib.sha256()
                    for block in iter(lambda:stream.read(1024*1024),b''):
                        check_cancelled();h.update(block)
                    if h.digest()!=expected:raise ValueError('Native source archive verification failed: '+name)
        check_cancelled();os.replace(temporary,destination)
        if legacy_stamp is not None and legacy.is_file() and (legacy.stat().st_mtime_ns, legacy.stat().st_size) == legacy_stamp:
            legacy.unlink()  # Every retained member was copied and hash-verified above.
        for name,path in sources.items():
            check_cancelled()
            # Source references may point outside this project; only unlink the
            # local file/link after its exact bytes have been verified in ZIP.
            if path.parent.resolve().is_relative_to(root):path.unlink()
    finally:
        temporary.unlink(missing_ok=True)
    return destination
