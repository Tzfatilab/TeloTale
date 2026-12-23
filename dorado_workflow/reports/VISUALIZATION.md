# Single-read visualization standard

Presentation settings live in `assets/visualization_theme.json` and are consumed by Python, browser and R renderers. Biological calculations, calls, coordinates and filtering must remain unchanged.

| Meaning | Role | Color | Form |
|---|---|---|---|
| Canonical telomeric sequence | canonical | #6F4AA8 | Thick span band / motif blocks |
| Canonical density measurement | density | #2F6EA8 | Thin solid line, no area fill |
| Density allowing mismatches | mismatch_density | #A35D2D | Thin solid line |
| Mismatch extension / events | mismatch | #C26A2E | Narrow span / thin motif marks |
| Subtelomere / mapping context | genomic_context / mapping | #5E6C7A | Separate contextual track |
| Canonical / selected call end | boundary | #6B7280 | Short / long dashed vertical guides and direct labels |

Purple is reserved for canonical sequence in biological motif plots; statistical population colors have their own independent roles. TVR presets and generated hues avoid canonical purple and mismatch orange/brown. TSQ retains its separate semantic color.

The canonical density area fill is removed. Mismatch-extension shading is decorative at 2.5% opacity; marks carry the information. Export preserves semantic line widths. Hover text and mismatch table text use neutral dark ink.

## Verification (2026-12-22)

- Regression checks preserve numerical arrays, source intervals, fit inputs, composition totals, coordinates, axis ranges and visibility.
- Browser checks: 34 full/half-width cases, 34 PNG exports and 32 reopened interactive HTML exports; no errors or heading overflow. Static Kaplan-Meier visuals support PNG only.
- Single-read full/half-width renderings and exported figures inspected; color-vision simulations cover protanopia, deuteranopia, tritanopia and luminance grayscale.
- Contrast against white: canonical 6.52:1; density 5.36:1; mismatch density 5.05:1; mismatch events 3.89:1; context 5.38:1; boundaries 4.83:1. Orange meets graphical contrast but is not used as small text on white.

Color alone is insufficient: labels, track placement, band thickness and distinct boundary dashes are required. Coincident density curves can overlap; legend toggles and named hover information remain available. Simulations approximate color vision and are not a claim of complete WCAG conformance. Pale decorative fills and gridlines are not authoritative data marks.
