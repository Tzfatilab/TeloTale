# Visualization standard

The shared scientific theme is
`src/telotale/reports/assets/visualization_theme.json`. Production Python and
browser JavaScript renderers consume it. Use semantic roles and plot-family
overrides rather than disconnected palettes. Interface tokens live in
`resources/design.json`. Presentation changes must preserve measurements,
coordinates, fitting, filtering and biological meaning.

## Semantic roles

Single-read plots use `singleRead.semantic` and `singleRead.nucleotides`, overriding
the generic theme for the restored read view:

| Meaning | Color | Visual form |
| --- | --- | --- |
| Canonical telomere/motifs | `#7C3AED` | Region band and motif blocks |
| Canonical density | `#3979CC` | Connected line |
| Density allowing mismatches | `#D4651B` | Connected line |
| Mismatch extension/motifs | `#008060` | Separate extension and marks |
| Subtelomere | `#000000` | Context segment |
| Genome mapping | `#276BD1` | Separate mapping track |

Distributions use `population`: shorter purple `#8050B0`, longer teal `#007F76`,
combined charcoal `#343A40`, observed neutral gray `#DDE2E8`. Do not imply observed
reads belong to a fitted population without classification. Preserve direct median
labels, subtle fills and existing legend visibility/settings.

`barcodeDistribution` retains green ordinary reads, purple short reads and dark
summary bars. `readLength` retains coral total-read length, a thin green connected
telomere line with small markers and a prominent solid blue running median.
Do not replace plot-family styles globally with the generic semantic palette.

## Interaction and accessibility

Use the reusable Export component for PNG/interactive HTML where supported; export
current data and selected settings. Keep labels, legends, hover values, units and
number formatting consistent. Preserve interactions and reference lines.

Use labels, spatial association and appropriate forms alongside color. Check
contrast, color-vision simulations and grayscale when changing palettes. Faint
fills/gridlines are not the only information source. Avoid unnecessary borders
or markers. Verify full/compact widths, toolbar/label overlap and exported output.
Simulations alone do not establish universal accessibility conformance.
