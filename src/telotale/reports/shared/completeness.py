"""Filter optional completeness overlays in a published Plotly copy."""
import re

def _hide_completeness(figure):
    """Hide completeness overlays in the embedded copy, retaining menu indexes.

    Args:
        figure: Plotly figure to annotate or style.

    Returns:
        None.
    """
    for trace in figure['data']:
        if re.search(r'censor|kaplan|\bKM\b|completeness|^complete reads', str(trace.get('name', '')), re.I):
            # The rug repeats observations already counted in the histogram.
            # Retain its slot so saved count/percentage updates keep their targets.
            trace.clear()
            trace.update(type='scatter', x=[], y=[], visible=False, showlegend=False)
    layout = figure['layout']
    title = layout.get('title')
    if isinstance(title, str):
        layout['title'] = re.sub(r'\s*\|\s*(?:complete|censored|unknown):\s*\d+', '', title, flags=re.I)
    elif isinstance(title, dict) and isinstance(title.get('text'), str):
        title['text'] = re.sub(r'\s*\|\s*(?:complete|censored|unknown):\s*\d+', '', title['text'], flags=re.I)
    if isinstance(layout.get('meta'), dict):
        layout['meta'].pop('read_completeness', None)
    for annotation in layout.get('annotations', []):
        if isinstance(annotation.get('text'), str):
            annotation['text'] = re.sub(
                r'\s*\|\s*(?:complete|censored|unknown):\s*\d+', '',
                annotation['text'], flags=re.IGNORECASE)
    layout['annotations'] = [a for a in layout.get('annotations', [])
                             if not re.search(r'censor|kaplan|\bKM\b|completeness', str(a.get('text', '')), re.I)]
    # No rug remains: attach the x axis to the main plot, without a blank lane.
    layout.setdefault('xaxis', {})['anchor'] = 'y'
    layout.setdefault('yaxis', {})['domain'] = [0, 1]
    layout.pop('yaxis2', None)
