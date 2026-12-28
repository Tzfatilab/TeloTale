"""Locate installed resources independently of checkout and working directory."""
from importlib.resources import files
from pathlib import Path


def package_root() -> Path:
    """Return this installed package directory for editable and wheel installs."""
    return Path(str(files('telotale')))


def resource_root() -> Path:
    """Return the directory containing bundled configs and scientific resources."""
    return package_root() / 'resources'
