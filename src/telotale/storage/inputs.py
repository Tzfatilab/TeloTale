"""Follow input directory links safely while retaining logical barcode paths."""
import fnmatch
import os
import re
from pathlib import Path


def input_files(root, patterns=('*',), *, check_cancelled=None):
    """Yield each resolved file once, stopping directory-link cycles.

    Paths keep their user-selected spelling, so linked barcode directory names
    still determine barcode identity. Broken links are ignored. Traversal errors
    are reported rather than silently claiming that an unreadable input is empty.
    Linking one input into different barcodes is rejected as an ambiguous assignment.
    """
    check = check_cancelled or (lambda: None)
    check()
    root = Path(root)
    seen_dirs, seen_files = {}, {}
    root_ancestors = {parent.resolve() for parent in root.parents}

    def matches(path):
        return any(fnmatch.fnmatch(path.name.lower(), p.lower()) for p in patterns)

    def fail(error):
        raise error

    def barcode(path):
        for component in (root.name, *path.relative_to(root).parts):
            match = re.fullmatch(r'barcode([0-9]+)', component, re.I)
            if match:
                return f'barcode{int(match[1]):02d}'
        return None

    def repeated(seen, identity, label):
        if identity in seen:
            previous = seen[identity]
            if previous and label and previous != label:
                raise ValueError(f'The same input is linked under both {previous} and {label}; use one barcode assignment')
            return True
        seen[identity] = label
        return False

    if root.is_file():
        if matches(root):
            yield root
        return
    for directory, folders, names in os.walk(root, followlinks=True, onerror=fail):
        check()
        path = Path(directory)
        identity = path.resolve()
        label = barcode(path)
        if repeated(seen_dirs, identity, label):
            folders[:] = []
            continue
        # An upward link can otherwise escape a barcode and pull in its
        # siblings before the visited-directory check eventually stops the loop.
        ancestors = root_ancestors | set(identity.parents) | {identity}
        folders[:] = sorted(name for name in folders
                            if not ((path / name).is_symlink() and (path / name).resolve() in ancestors))
        for name in sorted(names):
            check()
            file = path / name
            if not matches(file) or not file.is_file():
                continue
            resolved = file.resolve()
            if not repeated(seen_files, resolved, label):
                yield file
