# Configuration and parameters

Packaged defaults live in `telotale/resources/configs/default_config.json` and are
read through `ConfigManager`. Profiles, validation/migration and atomic persistence
live in `infrastructure/configuration/profiles.py`. Qt selects a profile and captures
its snapshot; it does not maintain a second set of scientific defaults.

Relative resource paths such as `data/references/...` resolve under the installed
resource root. Absolute user-selected references stay absolute. Old bundled paths
under `dorado_workflow/data` and moved TeloTale checkouts are rebased only when a
corresponding bundled resource exists. Saved profiles retain their existing
`TelomereAnalyzer/profiles.json` location.

The defaults file is the authority for density, minimum read length, mismatch/TVR
settings, short-telomere threshold, organism/reference presets, mapping thresholds and
methylation parameters. Explicit run options override the snapshot once in the
application layer. `min_read_length` is the canonical minimum-read-length setting;
a legacy alias must not supersede an explicit value. Unspecified CLI options retain
the saved settings. Refilter preserves detection options and changes only
supported post-detection thresholds.

`RunMode.REPORTS` preserves saved filters and rebuilds presentation only. Summary mode
controls compact output and retained read-detail policy. BAM methylation
remains an explicit analysis request; merely finding MM/ML tags does not select it.

Legacy `r_analysis` profile sections and `r_pipeline_config.json` snapshots remain
readable. They select the current Python engine; no old R processor API or engine
selector has been restored.

Shared model/reference paths are selected in App settings. Profiles can retain custom
paths or adopt shared choices using **Use app paths**. CLI `--config` selects its
configuration; explicit run parameters override supplied settings. See
[installation](../INSTALL.md). Users should never edit installed defaults.
