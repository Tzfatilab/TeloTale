"""Validate and apply explicit run options without depending on widgets."""
from telotale.application.refilter import _resolve_telomere_start
from telotale.contracts.analysis_settings import parse_tvr_patterns, validate_tvr_patterns

def apply_run_options(
        context,
        *,
        organism: str,
        methylation_type: str,
        non_pod5_trim_status: str,
        summary_only: bool,
        tvr_mode: str,
        tvr_manual: str,
        allow_mismatch: bool,
        read_length: str,
        max_distance_edge: str,
        max_telomere_start: str,
        min_density_threshold: str,
        short_telomere_threshold: str,
) -> None:
    """Apply advanced explicit run settings to workflow configuration."""
    basecalling_overrides = _build_basecalling_overrides(methylation_type)
    if basecalling_overrides:
        context.config_manager.update_basecalling_params(basecalling_overrides)

    nanotel_defaults = context.config_manager.get_nanotel_params()

    max_telomere_start = _resolve_telomere_start(
        nanotel_defaults, max_telomere_start, non_pod5_trim_status
    )
    max_distance_edge = max_telomere_start

    nanotel_overrides = _build_nanotel_overrides(
        context.config_manager,
        organism=organism,
        summary_only=summary_only,
        tvr_mode=tvr_mode,
        tvr_manual=tvr_manual,
        allow_mismatch=allow_mismatch,
        read_length=read_length,
        max_distance_edge=max_distance_edge,
        max_telomere_start=max_telomere_start,
        min_density_threshold=min_density_threshold,
        short_telomere_threshold=short_telomere_threshold,
    )
    if nanotel_overrides:
        context.config_manager.update_nanotel_params(nanotel_overrides)
    context.config_manager.update_nanotel_params({"input_trim_status": non_pod5_trim_status})


def _build_basecalling_overrides(methylation_type: str) -> dict:
    """Convert explicit run methylation selection into Dorado basecalling overrides."""
    mode = (methylation_type or "").strip().lower()

    if mode == "none":
        return {"modified_bases": ""}

    if mode == "5mcpg":
        return {"modified_bases": "5mCG"}

    if mode == "5mcpg + 5hmcpg":
        return {"modified_bases": "5mCG_5hmCG"}

    return {}


def _build_nanotel_overrides(
        config_manager,
        *,
        organism: str,
        summary_only: bool,
        tvr_mode: str,
        tvr_manual: str,
        allow_mismatch: bool,
        read_length: str,
        max_distance_edge: str,
        max_telomere_start: str,
        min_density_threshold: str,
        short_telomere_threshold: str,
) -> dict:
    """Convert explicit run NanoTel advanced options into NanoTel overrides."""
    overrides = {"summary_only": bool(summary_only)}

    short_threshold = _parse_int(short_telomere_threshold)
    if short_threshold is not None:
        if short_threshold <= 0:
            raise ValueError("Short telomere threshold must be greater than zero")
        overrides["short_telomere_threshold_bp"] = short_threshold

    density = _parse_float(min_density_threshold)
    if density is not None:
        overrides["min_density"] = density
        overrides["density_threshold"] = density

    max_start = _parse_int(max_telomere_start)
    if max_start is not None:
        overrides["max_telomere_start"] = max_start

    if max_start is not None:
        overrides["max_edge_distance"] = max_start

    min_read_length = _parse_int(read_length)
    if min_read_length is not None:
        # The form/request name maps to the canonical filtering parameter.
        # Writing the legacy alias alone leaves a saved/default minimum active.
        overrides["min_read_length"] = min_read_length

    if isinstance(tvr_mode, (set, list, tuple)):
        modes = {str(mode).strip().lower() for mode in tvr_mode}
    else:
        mode_text = str(tvr_mode or "").strip().lower()
        modes = {
            mode.strip()
            for mode in mode_text.replace(",", "+").split("+")
            if mode.strip() and mode.strip() != "none"
        }

    tvr_patterns = []
    if "use preset" in modes:
        tvr_patterns.extend(config_manager.get_tvr_patterns(organism))
    if "tsq1" in modes:
        tvr_patterns.append(config_manager.get_tsq1_pattern())
    if "enter manual" in modes or "manual" in modes:
        tvr_patterns.extend(_parse_patterns(tvr_manual))

    canonical = config_manager.config["nanotel"]["telomere_pattern"].upper()
    validate_tvr_patterns(tvr_patterns, canonical)

    # Preserve selection order while removing patterns duplicated across modes.
    overrides["tvr_patterns"] = list(dict.fromkeys(tvr_patterns))
    # One-mismatch detection applies to canonical motifs; variant patterns stay
    # exact. Preset mode keeps canonical detection exact as before.
    max_mismatch = (
        0 if "use preset" in modes else int(bool(allow_mismatch))
    )
    overrides["max_mismatch"] = max_mismatch

    return overrides


def _parse_int(value: str):
    """Safely parse an integer from a explicit run string field."""
    value = str(value or "").strip()
    if not value:
        return None
    return int(value)


def _parse_float(value: str):
    """Safely parse a floating-point value from a explicit run string field."""
    value = str(value or "").strip()
    if not value:
        return None
    return float(value)


def _parse_patterns(value: str) -> list:
    """Normalize comma-, semicolon- or whitespace-separated motifs into a list."""
    return parse_tvr_patterns(value)
