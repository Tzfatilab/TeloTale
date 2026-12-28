"""Stable motif colors shared by overview, barcode and read presentations."""
import colorsys
import hashlib
from telotale.reports.shared.visualization import visualization_theme, semantic_color

# Canonical repeats are context, never a TVR category. Preset variants receive
# distinct colors; reverse complements share the same biological motif color.
PRESET = visualization_theme()['motifs']


def motif_color(label):
    """Keep a motif's color stable even when another barcode lacks that motif.

    Args:
        label: Display label.

    Returns:
        Deterministic hexadecimal display color for the motif label.
    """
    if label == 'TSQ':
        return semantic_color('tsq')
    if label == 'Canonical' or label.endswith(' (canonical)'):
        return semantic_color('canonical')
    # Mismatch sequences are combined into one presentation category.
    if label == 'Mismatch':
        return semantic_color('mismatch')
    motif = label.upper()
    reverse = motif.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    for key in (motif, reverse):
        if key in PRESET:
            return PRESET[key]
    # User-defined motifs get deterministic hues rather than one purple fallback.
    key = min(motif, reverse)
    hue = int(hashlib.sha256(key.encode()).hexdigest()[:8], 16) / 0x100000000
    # Reserve purple for canonical sequence and orange/brown for mismatches.
    # Shift conflicting user-defined TVR hues into the green range, stably.
    if .055 <= hue <= .17 or .66 <= hue <= .90:
        hue = .27 + (hue * .19)
    lightness = .40
    rgb = colorsys.hls_to_rgb(hue, lightness, .48)
    def contrast(color):
        linear = [(v / 12.92 if v <= .04045 else ((v + .055) / 1.055) ** 2.4) for v in color]
        return 1.05 / (sum(v * w for v, w in zip(linear, (.2126, .7152, .0722))) + .05)
    while contrast(rgb) < 4.6:
        lightness -= .01
        rgb = colorsys.hls_to_rgb(hue, lightness, .48)
    return '#' + ''.join(f'{round(channel * 255):02X}' for channel in rgb)
