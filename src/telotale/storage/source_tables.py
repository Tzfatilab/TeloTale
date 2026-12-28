"""Read retained source schemas/text and write literal workbook cells."""
from pathlib import Path
import re

from openpyxl import load_workbook
from telotale.storage.discovery import source_files
from telotale.storage.source_schema import table_name


def retained_name(name):
    return name in {'NanoTel text outputs', 'NanoTel Statistics', 'Run metadata', 'Barcode source counts',
                    'Read motifs', 'Read repeat summaries', 'Read mappings', 'Barcode figures', 'KM by barcode',
                    'KM run statistics', 'NanoTel analysis facts', 'Report sources'} or bool(
        re.fullmatch(r'(?:(?:filtered|final|audit|km)_)?barcode\d+', name))


def text_outputs(root):
    """Only generator-owned per-barcode text outputs, never arbitrary user files."""
    root = Path(root).resolve()
    for path in source_files(root, '*.txt'):
        match = re.fullmatch(r'(barcode\d+)_(?:reads_ids|results)\.txt', path.name, re.I)
        if match and path.resolve().is_relative_to(root):
            yield path


def retained_text(results_root, filename):
    """Read a retired text report from its verified workbook copy."""
    root = Path(results_root)
    native = list(source_files(root, filename))
    if len(native) == 1:
        return native[0].read_text(encoding='utf-8-sig')
    from telotale.storage.output_paths import report_workbook_candidates
    for path in report_workbook_candidates(root):
        if not path.is_file():
            continue
        book = load_workbook(path, read_only=True, data_only=True)
        try:
            title = '_source_NanoTel text outputs'
            if title not in book.sheetnames:
                continue
            matches = {}
            for name, part, content in list(book[title].values)[1:]:
                if isinstance(name, str) and Path(name).name == filename:
                    matches.setdefault(name, []).append((part, content or ''))
            if len(matches) == 1:
                parts = sorted(next(iter(matches.values())))
                if [part for part, _ in parts] == list(range(1, len(parts) + 1)):
                    return ''.join(content for _, content in parts)
        finally:
            book.close()
    return ''


def append_text(sheet, row):
    for value in row:
        if isinstance(value, str) and len(value) > 32767:
            raise ValueError('Source value exceeds the Excel cell limit; source CSVs were retained')
    sheet.append(list(row))
    row_number = getattr(sheet, '_retained_row_count', 0) + 1
    sheet._retained_row_count = row_number
    for column in range(1, len(row) + 1):
        cell = sheet.cell(row_number, column)
        if isinstance(cell.value, str):
            cell.data_type = 's'
