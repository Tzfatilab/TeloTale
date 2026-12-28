"""Native Python methylation figures and an offline replacement for Shiny.

The plot inputs remain the processed R-compatible site table. Cell-line styles
come from the application's shared palette. Plotly and its export component are
embedded so that saved HTML works without a server or network connection.
"""
from __future__ import annotations

import html
import json
import math
from pathlib import Path

from telotale.infrastructure.configuration.visualization import categorical_style, visualization_theme, browser_visualization_runtime
from telotale.analysis.post_analysis.methylation_data import _json_safe, prepare_interactive_data


def _labels(rows, key):
    return list(dict.fromkeys(r[key] for r in rows))


def _safe_filename(label):
    """Reference names are labels, never directory paths."""
    return ''.join(c if c.isalnum() or c in '._-' else '_' for c in str(label))


def create_static_plots(rows, output, width=12, height=8):
    """Write per-chromosome PNGs and the faceted overview without an R renderer."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    theme = visualization_theme()
    chromosomes, cell_lines = _labels(rows, 'chromosome'), _labels(rows, 'cell_line')
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    symbols = ['o', '^', 's', 'D', 'v', 'X', 'P', '*']
    def draw(ax, chromosome, sized=True):
        subset = [r for r in rows if r['chromosome'] == chromosome]
        scores = [r['score'] for r in subset if r['score'] is not None and math.isfinite(r['score'])]
        low, high = (min(scores), max(scores)) if scores else (0, 0)
        for index, cell_line in enumerate(cell_lines):
            data = [r for r in subset if r['cell_line'] == cell_line and r['start_pos'] is not None and r['fraction_modified'] is not None
                    and (not sized or r['score'] is not None)]
            if not data:
                continue
            style = categorical_style(cell_line)
            sizes = [16 + 100 * ((r['score'] - low) / (high - low) if high > low else .5) for r in data] if sized else 8
            ax.scatter([r['start_pos'] for r in data], [r['fraction_modified'] for r in data],
                       s=sizes, alpha=.6 if sized else .4, color=style['color'],
                       marker=symbols[index % len(symbols)], linewidths=0, label=str(cell_line))
        ax.set_title(str(chromosome), fontsize=12)
        ax.set_xlabel('Position (bp)')
        ax.set_ylabel('Fraction Modified')
        ax.set_axisbelow(True)
        ax.grid(color='#E6E9ED', linewidth=.5)
        ax.spines[['top', 'right']].set_visible(False)
    files = []
    for chromosome in chromosomes:
        figure = Figure(figsize=(width, height), layout='constrained', facecolor='white')
        FigureCanvasAgg(figure)
        ax = figure.subplots()
        draw(ax, chromosome)
        ax.set_title('Methylation Pattern - ' + str(chromosome), color=theme['font']['color'])
        cell_legend = ax.legend(title='Cell Line', loc='upper center', bbox_to_anchor=(.35, -.12),
                                ncol=max(1, min(4, len(cell_lines))))
        ax.add_artist(cell_legend)
        scores = [r['score'] for r in rows if r['chromosome'] == chromosome and r['score'] is not None and math.isfinite(r['score'])]
        if scores:
            low, high = min(scores), max(scores)
            values = sorted(set([low, (low + high) / 2, high]))
            handles = [ax.scatter([], [], s=16 + 100 * ((v - low) / (high - low) if high > low else .5),
                                  color='#697582', alpha=.6) for v in values]
            ax.legend(handles, [format(v, 'g') for v in values], title='Coverage',
                      loc='upper center', bbox_to_anchor=(.82, -.12), ncol=len(values))
        path = output / ('methylation_' + _safe_filename(chromosome) + '.png')
        figure.savefig(path, dpi=300)
        figure.clear()
        files.append(str(path))
    ncols = max(1, math.ceil(math.sqrt(len(chromosomes))))
    nrows = math.ceil(len(chromosomes) / ncols)
    figure = Figure(figsize=(16, 12), layout='constrained', facecolor='white')
    FigureCanvasAgg(figure)
    axes = figure.subplots(nrows, ncols, squeeze=False).flat
    for i, ax in enumerate(axes):
        if i < len(chromosomes):
            draw(ax, chromosomes[i], sized=False)
        else:
            ax.set_visible(False)
    figure.suptitle('Methylation Overview - All Chromosomes', color=theme['font']['color'])
    handles, labels = figure.axes[0].get_legend_handles_labels()
    if handles:
        figure.legend(handles, labels, title='Cell Line', loc='outside lower center', ncol=max(1, min(4, len(labels))))
    overview = output / 'methylation_overview.png'
    figure.savefig(overview, dpi=300)
    figure.clear()
    return dict(chromosome_plots=files, overview_plot=str(overview))


def write_interactive_plot(rows, path):
    """Save chromosome/cell-line filters and current-view export in one offline HTML."""
    from plotly.offline import get_plotlyjs
    path = Path(path)
    from telotale.infrastructure.resources import package_root
    assets = package_root() / 'reports' / 'assets'
    chromosomes, cell_lines = _labels(rows, 'chromosome'), _labels(rows, 'cell_line')
    viewer_rows = [dict(row, fraction_modified_pct=display['fraction_modified_pct'])
                   for row, display in zip(rows, prepare_interactive_data(rows))]
    data = json.dumps(_json_safe(viewer_rows), ensure_ascii=False, allow_nan=False).replace('<', '\\u003c')
    styles = json.dumps({str(label): categorical_style(label) for label in cell_lines}).replace('<', '\\u003c')
    choices = lambda values: ''.join('<option value="' + html.escape(str(i), quote=True) + '">' + html.escape(str(label)) + '</option>' for i, label in enumerate(values))
    runtime = browser_visualization_runtime()
    code = """
const rows=DATA, styles=STYLES;
const chromosomes=[...new Set(rows.map(r=>r.chromosome))], cells=[...new Set(rows.map(r=>r.cell_line))];
const chr=document.getElementById('chromosome'), cell=document.getElementById('cell-lines');
const graph=document.getElementById('methylation-plot');
async function render(){
 const chromosome=chromosomes[Number(chr.value)];
 document.querySelector('h2').textContent='Methylation profiles - '+String(chromosome);
 const selected=new Set([...cell.selectedOptions].map(o=>cells[Number(o.value)]));
 const traces=[];
 for(const label of cells){
  if(!selected.has(label))continue;
  const data=rows.filter(r=>r.chromosome===chromosome&&r.cell_line===label);
  if(!data.length)continue;
  const style=styles[String(label)], maxScore=data.reduce((maximum,r)=>Math.max(maximum,r.score||0),0);
  traces.push({type:'scatter',mode:'markers',name:String(label),legendgroup:String(label),
   x:data.map(r=>r.start_pos),y:data.map(r=>r.fraction_modified),
   marker:{color:style.color,symbol:style.symbol,size:data.map(r=>r.score),sizemode:'diameter',sizeref:maxScore>0?maxScore/16:1,sizemin:2,line:{width:0}},
   customdata:data.map(r=>[r.score,r.Ncanonical,r.Nmod,r.fraction_modified_pct,r.barcode]),
   hovertemplate:'Position: %{x}<br>Number of hits: %{customdata[0]}<br>Canonical C: %{customdata[1]}<br>Modified C: %{customdata[2]}<br>Fraction Modified: %{customdata[3]}%<br>Barcode: %{customdata[4]}<extra>%{fullData.name}</extra>'});
 }
 await Plotly.react(graph,traces,{title:{text:'Chromosome: '+String(chromosome)},
  xaxis:{title:{text:'Position (bp)'},gridcolor:'#F0F2F5'},yaxis:{title:{text:'Fraction Modified'},gridcolor:'#F0F2F5'},
  paper_bgcolor:'white',plot_bgcolor:'white',font:{family:'Arial, sans-serif',color:'#243746',size:12},
  margin:{t:55,b:65,l:65,r:20},legend:{orientation:'h',y:-.2},
  annotations:traces.length?[]:[{text:'No sites selected',xref:'paper',yref:'paper',x:.5,y:.5,showarrow:false}]},
  {responsive:true,displaylogo:false,displayModeBar:'hover'});
}
for(const option of cell.options)option.selected=true;
chr.addEventListener('change',render);cell.addEventListener('change',render);render();
""".replace('const rows=DATA, styles=STYLES;', 'const rows=' + data + ', styles=' + styles + ';')
    document = ('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
                '<title>Methylation viewer</title><style>body{font:14px Arial,sans-serif;color:#243746;background:#f7f9fc;margin:0;padding:20px}'
                'main{max-width:1400px;margin:auto}section{background:white;border:1px solid #dce4ef;border-radius:12px;padding:16px}'
                'h2{font-size:20px;margin:0}label{display:inline-flex;align-items:center;gap:8px;margin:12px 18px 8px 0}'
                'select{font:inherit;max-width:260px}#methylation-plot{min-height:550px}.filters{display:flex;align-items:center;flex-wrap:wrap}</style>'
                + runtime + '<script>' + get_plotlyjs() + '</script></head><body><main><section>'
                '<h2>Methylation profiles</h2><div class="filters"><label for="chromosome">Chromosome <select id="chromosome">' + choices(chromosomes)
                + '</select></label><label for="cell-lines">Cell lines <select id="cell-lines" multiple size="3">' + choices(cell_lines)
                + '</select></label></div><div id="methylation-plot" role="img" aria-label="Methylation by reference position"></div>'
                '</section></main><script>' + code + '</script><script>' + (assets / 'graph_export.js').read_text(encoding='utf-8')
                + '</script></body></html>')
    path.write_text(document, encoding='utf-8')
    return str(path)
