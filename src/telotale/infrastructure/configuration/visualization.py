"""Presentation-only scientific styling shared with browser and R renderers.

Never change coordinates, measured values, scales, filtering or category identity.
"""
import json
from telotale.infrastructure.resources import package_root
from functools import lru_cache


@lru_cache(maxsize=1)
def visualization_theme():
    from telotale.infrastructure.configuration.design import scientific_theme
    return scientific_theme()


def semantic_color(role):
    return visualization_theme()['semantic'][role]


def categorical_style(label):
    """Stable styles independent of which categories a particular plot contains."""
    theme = visualization_theme()
    number = 0
    for char in str(label):
        number = (number * 131 + ord(char)) % 2147483647
    index = number % len(theme['categorical'])
    shape = (number * 17 + number // len(theme['categorical'])) % len(theme['symbols'])
    return dict(color=theme['categorical'][index], symbol=theme['symbols'][shape], r_shape=theme['r_shapes'][shape])


def browser_visualization_runtime():
    """Inline configuration before any chart; no fetch, server or CDN required."""
    assets = package_root() / 'reports/assets'
    config = json.dumps(visualization_theme(), separators=(',', ':')).replace('<', '\u003c')
    variables = ':root{' + ''.join('--viz-' + key.replace('_', '-') + ':' + value + ';' for key, value in visualization_theme()['semantic'].items()) + '}'
    return ('<style id="report-visualization-style">' + variables
            + (assets / 'graph_export.css').read_text(encoding='utf-8')
            + '</style><script>window.reportVisualizationTheme=' + config + ';\n'
            + (assets / 'visualization_style.js').read_text(encoding='utf-8') + '\n</script>')
