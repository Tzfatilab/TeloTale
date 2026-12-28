"""Workbook serialization with cooperative cancellation and explicit ZIP cleanup."""
from zipfile import ZipFile, ZIP_DEFLATED
from openpyxl.writer.excel import ExcelWriter
from telotale.infrastructure.system.cancellation import CancellableWriter


def save_cancellable(workbook, stream, check_cancelled):
    """Close the ZIP archive before its temporary stream, including on cancellation."""
    with ZipFile(CancellableWriter(stream, check_cancelled), 'w', ZIP_DEFLATED,
                 allowZip64=True) as archive:
        ExcelWriter(workbook, archive).save()


def close_streaming_workbook(workbook):
    """Release worksheet streams and temporary XML on success or cancellation."""
    from pathlib import Path
    for sheet in workbook.worksheets:
        if workbook.write_only and not sheet.closed:
            try:
                sheet.close()
            except Exception:
                pass  # Cleanup must not replace the original export failure.
        writer = getattr(sheet, '_writer', None)
        if writer is not None and Path(writer.out).exists():
            writer.cleanup()
    workbook.close()


def configure_sheet_scratch(sheet, directory):
    """Allocate this write-only sheet's XML on the report disk when first used.

    openpyxl's streaming writer uses a private writer API. Keep that dependency
    in this adapter; normal writer cleanup and its exit-time registry still own
    the XML file, including on cancellation.
    """
    import os
    import tempfile
    from types import MethodType
    from openpyxl.worksheet._writer import WorksheetWriter, ALL_TEMP_FILES

    def get_writer(ws):
        if ws._writer is None:
            descriptor, name = tempfile.mkstemp(prefix='worksheet-', suffix='.xml', dir=directory)
            os.close(descriptor)
            ALL_TEMP_FILES.append(name)
            try:
                ws._writer = WorksheetWriter(ws, out=name)
                ws._writer.write_top()
            except BaseException:
                # A failure before the first row has no worksheet stream for
                # normal cleanup to finish. Close the XML generator explicitly.
                if ws._writer is not None:
                    try:
                        ws._writer.close()
                    except Exception:
                        pass
                ws._writer = None
                ws._closed = True
                try:
                    os.unlink(name)
                except OSError:
                    pass  # Preserve the original disk/write error.
                if name in ALL_TEMP_FILES:
                    ALL_TEMP_FILES.remove(name)
                raise

    sheet._get_writer = MethodType(get_writer, sheet)
