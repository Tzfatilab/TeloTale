"""Chromosome distribution summaries from the shared post-filtered aggregates."""
from telotale.reports.shared.visualization import visualization_theme
from html import escape
import hashlib
from statistics import mean
from telotale.reports.shared.mapping_labels import chromosome_sort_key


def chromosome_section(cells, *, cutoff_bp=None):
    """Render means, descriptive statistics and quartiles without remapping.

    Args:
        cells: Chromosome summary records grouped by barcode.
        cutoff_bp: Short-telomere cutoff in base pairs; lengths below it are short. Default: None.

    Returns:
        HTML markup for chromosome section.
    """
    if not cells:
        return ''
    heading = '<section><h2><span class="number">7</span>Chromosome Comparison</h2>'
    import plotly.graph_objects as go
    colors = visualization_theme()['chromosomeComparison']
    # Natural chromosome ordering keeps chr10 after chr9, with X/Y at the end.
    cells = sorted(cells, key=lambda c: chromosome_sort_key(c['chromosome']))
    means = [mean(read['length_kb'] for read in c['observations']) for c in cells]
    dots = [(index, c, read) for index,c in enumerate(cells) for read in c.get('observations', [])]
    # Deterministic horizontal jitter separates molecules without altering lengths.
    # Numeric tick positions keep each cloud centered on its chromosome.
    x = [index + (int(hashlib.sha256(read['read_id'].encode()).hexdigest()[:8],16)/0xffffffff-.5)*.4
         for index,_,read in dots]
    figure = go.Figure(go.Scatter(
        x=list(range(len(cells))), y=[c['median_kb'] for c in cells],
        mode='markers', name='IQR', marker=dict(color=colors['mean'], size=0, opacity=0),
        error_y=dict(type='data', symmetric=False,
            array=[c['q3_kb']-c['median_kb'] for c in cells],
            arrayminus=[c['median_kb']-c['q1_kb'] for c in cells],
            color=colors['iqr'], thickness=3, width=4),
        customdata=[[c['q1_kb'], c['q3_kb'], c['reads'], c['chromosome'], average]
                    for c, average in zip(cells, means)],
        hovertemplate='%{customdata[3]}<br>Mean: %{customdata[4]:.3f} kb<br>25th percentile: %{customdata[0]:.3f} kb'
                      '<br>75th percentile: %{customdata[1]:.3f} kb<br>%{customdata[2]} reads<extra></extra>'))
    figure.add_trace(go.Scatter(x=x, y=[read['length_kb'] for _,_,read in dots],
        mode='markers', name='Individual reads', meta='read-links',
        marker=dict(color=colors['read'],size=6,opacity=colors['readOpacity']),
        customdata=[[read['barcode_id'],read['read_id'],escape(read['label']),c['chromosome']] for _,c,read in dots],
        hovertemplate='%{customdata[2]}<br>%{customdata[3]}<br>%{y:.3f} kb<br>Click to open read<extra></extra>'))
    # Draw the summary above the dots so its darker diamond remains legible.
    figure.data = (figure.data[1], figure.data[0])
    figure.add_trace(go.Scatter(x=list(range(len(cells))),
        y=means,
        mode='markers', name='Mean', marker=dict(color=colors['mean'], size=10, symbol='diamond'),
        customdata=[[c['chromosome'], c['reads']] for c in cells],
        hovertemplate='%{customdata[0]}<br>Mean: %{y:.3f} kb<br>%{customdata[1]} reads<extra></extra>'))
    figure.update_layout(template='plotly_white', height=350, meta=dict(plotFamily='chromosomeComparison'),
        margin=dict(l=65,r=20,t=20,b=65), showlegend=False,
        font=dict(family='Segoe UI, Arial', color='#12203c'),
        xaxis=dict(title='Chromosome', tickmode='array', tickvals=list(range(len(cells))),
            ticktext=[c['chromosome'] for c in cells], range=[-.6,len(cells)-.4]),
        yaxis=dict(title='Telomere length (kb)', type='linear', rangemode='tozero'))
    from telotale.reports.shared.plot_statistics import add_group_statistics
    add_group_statistics(figure, [(i, [r['length_kb'] for r in c['observations']]) for i,c in enumerate(cells)], include_median=False,
                         short_cutoffs={i: cutoff_bp / 1000 if cutoff_bp is not None else None for i in range(len(cells))})
    from telotale.reports.shared.short_telomeres import add_cutoff_line
    layout = figure.layout.to_plotly_json()
    add_cutoff_line(layout, cutoff_bp)
    figure.update_layout(layout)
    payload = figure.to_json().replace('<', '\\u003c')
    return (heading + '<p class="note">Small dots: individual reads (click to open) &middot; Diamonds: mean &middot; Vertical intervals: IQR (25th&ndash;75th percentile)</p>'
        # The n / mean / short-% header needs about 44 px per chromosome end; with
        # all 46 ends the page width overlaps them, so the plot scrolls instead.
        # The figure script must stay the plot's next sibling (barcode_router.js).
        f'<div class="chromosome-plot-scroll"><div class="saved-histogram composition-plot" '
        f'style="min-width:{125 + 20 + 44 * len(cells)}px"></div>'
        f'<script type="application/json" class="histogram-figure">{payload}</script></div>'
        '<p class="note">Post-filtered reads with unambiguous chromosome assignments. '
        'Quartiles use linear interpolation; a single read appears as a dot. '
        + 'Linear length axis.'
        + '</p></section>')
