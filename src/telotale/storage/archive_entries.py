"""Safe archive paths and read-only member records, independent of discovery."""
from pathlib import Path, PurePosixPath, PureWindowsPath
from dataclasses import dataclass
import fnmatch
import zipfile


def member_path(folder, name):
    """Reject archive traversal before creating files or removing sources.

    Args:
        folder: Directory used to locate or store artifacts.
        name: Name used for lookup, display or storage.

    Returns:
        Validated destination path for one safe archive member.
    """
    parts = PurePosixPath(name)
    if parts.is_absolute() or '..' in parts.parts or '\\' in name or ':' in name:
        raise ValueError('Unsafe report archive member: ' + name)
    target = folder.joinpath(*parts.parts)
    if not target.resolve().is_relative_to(folder.resolve()):
        raise ValueError('Report archive member escapes its folder')
    return target


@dataclass(frozen=True)
class ArchivedDetail:
    """A read-only archive member with the filename operations used by adapters."""
    archive: Path
    member: str

    @property
    def path(self):
        return member_path(self.archive.parent / "report_details", self.member)

    @property
    def name(self):
        return self.path.name

    @property
    def parent(self):
        return self.path.parent

    def with_name(self, name):
        return ArchivedDetail(self.archive, str(Path(self.member).with_name(name)).replace("\\", "/"))

    def read_bytes(self):
        with zipfile.ZipFile(self.archive) as saved:
            return saved.read(self.member)

    def read_text(self, encoding="utf-8"):
        return self.read_bytes().decode(encoding)


class ArchivedSource(ArchivedDetail):
    """Native source member retaining its original logical project path."""
    @property
    def path(self):
        return self.archive.parent.parent / self.member

    def __str__(self):
        return str(self.path)

    def __fspath__(self):
        return str(self.path)

    def is_file(self):
        return self.archive.is_file()

    def exists(self):
        with zipfile.ZipFile(self.archive) as book:
            return self.member in book.namelist()

    def resolve(self):
        return self.path

    def as_posix(self):
        return self.path.as_posix()

    def relative_to(self, root):
        return self.path.relative_to(root)

    def is_relative_to(self, root):
        return self.path.is_relative_to(root)

    def with_name(self, name):
        return type(self)(self.archive, str(Path(self.member).with_name(name)).replace(chr(92), '/'))

    def open(self, mode='r', encoding='utf-8-sig', newline=None):
        from contextlib import contextmanager
        import io
        @contextmanager
        def stream():
            with zipfile.ZipFile(self.archive) as book, book.open(self.member) as data:
                if 'b' in mode:
                    yield data
                else:
                    with io.TextIOWrapper(data, encoding=encoding, newline=newline) as text:
                        yield text
        return stream()


def archive_members(path, pattern='*', *, check_cancelled=None):
    check = check_cancelled or (lambda: None)
    check()
    with zipfile.ZipFile(path) as book:
        names = book.namelist()
        if len(names) != len(set(names)):
            raise ValueError('Duplicate native source archive members')
        for info in book.infolist():
            check()
            parts = PurePosixPath(info.filename)
            if parts.is_absolute() or PureWindowsPath(info.filename).drive or '..' in parts.parts or chr(92) in info.filename:
                raise ValueError('Unsafe native source archive member')
            if not info.is_dir() and fnmatch.fnmatch(Path(info.filename).name, pattern):
                yield ArchivedSource(path, info.filename)
