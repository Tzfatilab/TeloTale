"""Canonical post-analysis names and backwards-compatible saved-profile loading."""
from pathlib import Path

PIPELINE_CONFIG_NAME = "post_analysis_config.json"
LEGACY_PIPELINE_CONFIG_NAME = "r_pipeline_config.json"


def saved_pipeline_config(results):
    """Prefer the current snapshot; accept the legacy filename in existing runs.

    Old files are never rewritten or moved by report loading. If both snapshots
    exist after a recalculation, the current snapshot describes that latest run.
    """
    reports = Path(results) / "reports"
    for name in (PIPELINE_CONFIG_NAME, LEGACY_PIPELINE_CONFIG_NAME):
        path = reports / name
        if path.is_file():
            return path
    return reports / PIPELINE_CONFIG_NAME


def normalize_post_analysis_profile(config):
    """Upgrade an in-memory profile; explicit new settings take precedence.

    Merge nested mapping/methylation dictionaries so a partial new section does
    not discard legacy settings. ConfigManager supplies its own independent copy.
    """
    def merge(old, new):
        result = dict(old)
        for key, value in new.items():
            if isinstance(result.get(key), dict) and isinstance(value, dict):
                result[key] = merge(result[key], value)
            else:
                result[key] = value
        return result

    old = config.pop("r_analysis", {})
    new = config.get("post_analysis", {})
    if not isinstance(old, dict) or not isinstance(new, dict):
        raise ValueError("Post-analysis configuration must be a JSON object")
    config["post_analysis"] = merge(old, new)
    directories = config.get("directory_structure", {})
    if not isinstance(directories, dict):
        raise ValueError("Configuration section 'directory_structure' must be a JSON object")
    if "r_analysis" in directories:
        directories.setdefault("post_analysis", directories.pop("r_analysis"))
