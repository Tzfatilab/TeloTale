/* Offline exports for existing and lazily rendered report figures. */
(function installGraphExport() {
  window.reportInstallGraphExport=installGraphExport;
  if (window.reportGraphExportInstalled === 'v26') return;
  window.reportGraphExportCleanup?.();
  window.reportGraphExportInstalled = 'v26';
  const attached = new WeakSet();
  const NS = 'http://www.w3.org/2000/svg';
  // Function: save.
  // Inputs: blob (download content); filename (download filename)
  // Outputs: Saves the selected data or setting using this feature's existing destination.
  const save = (blob, filename) => {
    const url=URL.createObjectURL(blob),link=document.createElement('a');
    link.href=url;link.download=filename;document.body.appendChild(link);link.click();link.remove();
    setTimeout(()=>URL.revokeObjectURL(url),30000);
  };
  // Function: figureTitle.
  // Inputs: graph (Plotly graph element)
  // Outputs: Contextual export title containing the graph, barcode and read labels.
  const figureTitle = graph => {
    const heading=graph.closest('section,article')?.querySelector('h3,h2')?.cloneNode(true);
    heading?.querySelectorAll('.number').forEach(badge=>badge.remove());
    const original=heading?.textContent.trim() || graph.getAttribute('aria-label') || 'Telomere analysis';
    const shortTitles={
      'Telomeric Reads by Barcode':'Telomeric Reads',
      'Telomere Length by Barcode':'Telomere Lengths',
      'Telomere Length Distribution':'Telomere Distribution',
      'Telomere and Read Length per Read':'Read and Telomere Lengths',
      'TVR patterns - All Barcodes':'TVR patterns',
      'TVR patterns - Available Barcodes':'TVR patterns (Available Barcodes)',
      'TVR Position Along Telomeres':'TVR Positions',
      'Median Telomere Length by Chromosome and Barcode':'Chromosome Telomere Lengths',
      'Average Telomere Length by Chromosome and Barcode':'Chromosome Telomere Lengths',
      'Chromosome Comparison':'Telomere Lengths by Chromosome',
      'Telomeric repeat density':'Repeat Density',
      'Repeat composition in telomere region':'Repeat Composition',
      'Telomere Completeness & Kaplan-Meier Estimate':'Telomere Completeness',
      'Read completeness':'Read Completeness',
      'Kaplan-Meier telomere length':'KM Telomere Estimate'
    };
    const title=shortTitles[original]||original;
    const detail=graph.closest('#read-detail');
    const barcode=detail ? detail.dataset.barcodeLabel || [...detail.querySelectorAll('.breadcrumbs a')]
      .find(link=>/^#\/barcode\/[^/]+$/.test(link.getAttribute('href')))?.textContent.trim()
      : graph.closest('.barcode-page')?.dataset.label;
    const read=detail ? detail.dataset.readLabel || detail.querySelector('.read-summary-identity h2')?.textContent.trim() : '';
    const context=[barcode,read].filter(Boolean).join(' · ');
    return title+(context ? ' — '+context : '');
  };
  // Function: cleanStatistics.
  // Inputs: layout (figure layout)
  // Outputs: Removes duplicate group-statistic annotations from the supplied layout.
  const cleanStatistics=layout=>{
    for(const annotation of layout.annotations||[]){
      if(annotation.name!=='group-statistics')continue;
      annotation.text=annotation.text.split(/<br\s*\/?\s*>/i).map(line=>{
        const element=document.createElement('span');element.innerHTML=line;
        return element.textContent.match(/[-+]?\d[\d,]*(?:\.\d+)?/g)?.at(-1)||'—';
      }).join('<br>');
    }
  };
  // Summary cards are external to Plotly. Embed their displayed values in
  // exported figures as annotations, without recomputing component statistics.
  const includePopulationMedians=layout=>{
    const components=layout.meta?.twoPopulationSummary;
    if(!components||(layout.annotations||[]).some(a=>a.name==='population-median-value'))return;
    layout.yaxis={...layout.yaxis,domain:[0,.86]};
    layout.annotations=[...(layout.annotations||[]),...components.map((c,k)=>({
      xref:'x',yref:'paper',x:c.median,y:.99,showarrow:false,
      yanchor:'top',text:(k===0?'Shorter':'Longer')+' population median<br><b>'+(c.median/1000).toFixed(2)+' kb</b>',
      font:{size:12,color:c.color||window.reportPopulationStyle.colors[k===0?'shorter':'longer']},align:'center'
    }))];
  };
  // Function: svgFromURL.
  // Inputs: url (SVG data URL)
  // Outputs: Parsed SVGElement decoded from the data URL; invalid markup raises an error.
  const svgFromURL = url => {
    const payload=url.slice(url.indexOf(',')+1);
    const text=url.slice(0,url.indexOf(',')).includes(';base64') ? atob(payload) : decodeURIComponent(payload);
    const documentSVG=new DOMParser().parseFromString(text,'image/svg+xml');
    if (documentSVG.querySelector('parsererror')) throw Error('Could not create the SVG image.');
    return documentSVG.documentElement;
  };
  // Function: snapshot.
  // Inputs: graph (Plotly graph element)
  // Outputs: Promise resolving to a standalone SVGElement showing the current figure state.
  const snapshot = async graph => {
    if (graph.matches('svg.km-interval')) {
      const svg=graph.cloneNode(true), originals=[graph,...graph.querySelectorAll('*')];
      [svg,...svg.querySelectorAll('*')].forEach((element,index)=>{
        const computed=getComputedStyle(originals[index]);
        ['fill','stroke','stroke-width','font-family','font-size','font-weight','text-anchor'].forEach(key=>element.style.setProperty(key,computed.getPropertyValue(key)));
      });
      svg.setAttribute('width',graph.viewBox.baseVal.width||360);
      svg.setAttribute('height',graph.viewBox.baseVal.height||112);
      return svg;
    }
    if (!graph._fullLayout || !window.Plotly) throw Error('Wait for the graph to finish loading.');
    const figure=JSON.parse(JSON.stringify({data:graph.data,layout:graph.layout}));
    const layout=figure.layout;
    cleanStatistics(layout);
    includePopulationMedians(layout);
    const tracks=graph.classList.contains('read-density-chart');
    const heatmap=figure.data.some(trace=>trace.type==='heatmap');
    let width=tracks?1100:900,height=tracks?Math.max(650,graph.layout.height||0):heatmap?Math.max(420,Math.min(800,(figure.data[0].y?.length||6)*42+150)):560;
    if(layout.meta?.barcodeLengthScale){width=Math.max(1100,figure.data.length*60);height=720;}
    layout.font={family:'Arial, Helvetica, sans-serif',size:12,color:'#222222'};
    layout.paper_bgcolor='white';layout.plot_bgcolor='white';layout.title={text:''};
    layout.margin={l:tracks?130:heatmap?180:80,r:tracks?(graph.reportGenomicModel?25:240):heatmap?120:30,t:tracks?45:20,b:tracks?80:85,autoexpand:true};
    if((layout.annotations||[]).some(a=>a.name==='barcode-selection-scope'))layout.margin.t=Math.max(42,layout.margin.t);
    if(layout.meta?.twoPopulationSummary&&(layout.annotations||[]).some(a=>a.name==='short-telomere-cutoff-label'))layout.margin.t=Math.max(36,layout.margin.t);
    if((layout.annotations||[]).some(a=>a.name==='group-statistics')){
      layout.margin.t=(layout.updatemenus||[]).length?170:130;layout.margin.l=125;height+=110;
      // Each column's n / mean / short-% values need about 44 px at 12 px type;
      // at a fixed 900 px, plots with many groups (46 chromosome ends) overlap them.
      const groups=layout.annotations.filter(a=>a.name==='group-statistics').length;
      width=Math.max(width,layout.margin.l+layout.margin.r+groups*44);
    }
    Object.entries(layout).forEach(([key,axis])=>{
      if(!/^[xy]axis\d*$/.test(key)||!axis)return;
      axis.tickfont={family:'Arial, Helvetica, sans-serif',size:11,color:'#222222'};
      axis.title=typeof axis.title==='string'?{text:axis.title}:axis.title||{};
      axis.title.font={family:'Arial, Helvetica, sans-serif',size:13,color:'#222222'};
      axis.title.standoff=12;
      if(axis.visible!==false && axis.showticklabels!==false) {
        axis.showline=!heatmap;axis.linecolor='#333333';axis.linewidth=1;
        axis.ticks=heatmap?'':'outside';axis.ticklen=4;axis.tickcolor='#333333';
        axis.showgrid=!heatmap && key.startsWith('y');axis.gridcolor='#e8e8e8';axis.gridwidth=1;
        axis.zeroline=false;axis.automargin=true;
      }
    });
    layout.legend=tracks?{...layout.legend,orientation:'v',x:graph.reportGenomicModel ? .81 : 1.02,y:1,xanchor:'left',yanchor:'top',font:{size:11},bgcolor:'rgba(255,255,255,0)'}:
      {...layout.legend,orientation:'h',x:.5,xanchor:'center',y:-.14,yanchor:'top',font:{size:11},bgcolor:'rgba(255,255,255,0)'};
    if(tracks && layout.legend2)layout.legend2={...layout.legend2,orientation:'v',x:graph.reportGenomicModel ? .81 : 1.02,xanchor:'left',y:graph.reportGenomicModel ? layout.yaxis2.domain[1] : .62,yanchor:'top',maxheight:.65,font:{size:11}};
    (layout.annotations||[]).forEach(annotation=>{annotation.font={...annotation.font,family:window.reportVisualizationTheme?.font.family||'Arial, Helvetica, sans-serif',size:annotation.font?.size||12};});
    figure.data.forEach(trace=>{
      if(trace.line?.width>0&&!trace.meta?.twoPopulationRole&&!trace.meta?.preserveVisualForm&&!window.reportVisualization?.readLengthRole(trace))trace.line.width=Math.max(1.5,Math.min(2,trace.line.width));
      if(trace.colorbar)trace.colorbar={...trace.colorbar,tickfont:{size:11},title:{...(typeof trace.colorbar.title==='string'?{text:trace.colorbar.title}:trace.colorbar.title),font:{size:12}}};
    });
    // The read-composition legend lives beside Plotly in the interactive page.
    const composition=graph.closest('.read-composition-layout');
    if (composition && figure.data.some(trace=>trace.type==='pie')) {
      const legendRows=[...composition.querySelectorAll('.read-composition-legend li')];
      figure.data=figure.data.map(trace=>trace.type!=='pie' ? trace : {...trace,showlegend:true,textinfo:'none',domain:{x:[0,.48],y:[.1,.9]},
        labels:trace.labels.map((label,index)=>{
          const percentage=legendRows[index]?.querySelector('strong')?.textContent.trim();
          return label+(percentage ? ' — '+percentage : '');
        })});
      width=800;height=Math.max(360,legendRows.length*22+60);
      layout.showlegend=true;layout.margin={l:20,r:20,t:20,b:20};
      layout.legend={x:.55,y:.5,xanchor:'left',yanchor:'middle',orientation:'v',font:{size:12},bgcolor:'rgba(255,255,255,0)'};
      (layout.annotations||[]).forEach(annotation=>{
        if((annotation.xref||'paper')==='paper' && (annotation.yref||'paper')==='paper' && annotation.x===.5 && annotation.y===.5) {
          annotation.x=.24;annotation.y=.5;
          annotation.xanchor='center';annotation.yanchor='middle';annotation.align='center';
        }
      });
    }
    layout.width=width;layout.height=height;
    window.reportPopulationStyle?.positionMedians(layout,width);
    window.reportPopulationStyle?.positionCutoff(layout);
    const target=document.createElement('div');
    target.style.cssText=`position:absolute;left:-20000px;top:0;width:${width}px;height:${height}px`;
    document.body.appendChild(target);
    let svg,overlay;
    try {
      await Plotly.newPlot(target,figure.data,layout,{staticPlot:true,displayModeBar:false});
      if(graph.reportGenomicModel && window.genomicConnector) {
        const connector=window.genomicConnector(target._fullLayout,graph.reportGenomicModel);
        await Plotly.relayout(target,{shapes:[...(target.layout.shapes||[]).filter(s=>s.name!=='genomic-connector'),...connector]});
      }
      svg=svgFromURL(await Plotly.toImage(target,{format:'svg',width,height}));
      overlay=graph.reportExportOverlay?.(Math.max(3,2400/width),target._fullLayout);
    } finally {Plotly.purge(target);target.remove();}
    if (overlay) {
      const image=document.createElementNS(NS,'image');
      for(const key of ['x','y','width','height']) image.setAttribute(key,overlay[key]);
      image.setAttribute('href',overlay.href);
      image.setAttributeNS('http://www.w3.org/1999/xlink','xlink:href',overlay.href);
      svg.appendChild(image);
    }
    return svg;
  };
  // Function: exportGraph.
  // Inputs: graph (Plotly graph element); format (display-value formatter)
  // Outputs: Promise completing after the PNG or interactive-HTML download is prepared.
  const exportGraph = async (graph,format) => {
    // Distribution changes render asynchronously; export the settled live view.
    if(graph.populationRender)await graph.populationRender;
    if(graph.reportResponsiveRender)await graph.reportResponsiveRender;
    if(format==='html') {
      const bundle=[...document.scripts].find(script=>script.textContent.includes('plotly.js v'))?.textContent;
      if(!bundle||!graph.data)throw Error('Interactive export is unavailable for this figure.');
      const title=figureTitle(graph);
      const sharedStyle=document.getElementById('report-visualization-style')?.textContent||'';
      const sharedRuntime=window.reportInstallVisualization
        ? 'window.reportVisualizationTheme='+JSON.stringify(window.reportVisualizationTheme).replace(/</g,'\\u003c')+';('+window.reportInstallVisualization.toString()+')();('+installGraphExport.toString()+')();'
        : '';

      // Function: escape.
      // Inputs: value (value to inspect or format)
      // Outputs: Escaped text safe for insertion into HTML.
      const escape=value=>value.replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
      if(graph.reportInteractiveRead&&window.renderReadTracks) {
        const payload=JSON.stringify(graph.reportInteractiveRead).replace(/</g,'\\u003c');
        const current=JSON.stringify({data:graph.data,layout:graph.layout}).replace(/</g,'\\u003c');
        const readRuntime=['reportExpandTrackPayload','reportObservedMotifs','motifDisplayPriority','compareMotifDisplayPriority','selectWholeTvrMatches','readMappingSummary','readRepeatSummary','renderReadTracks']
          .filter(name=>typeof window[name]==='function').map(name=>'window.'+name+'='+window[name].toString()+';').join('');
        const genomicRuntime=window.reportInstallGenomicMapping
          ? '('+window.reportInstallGenomicMapping.toString()+')();window.reportReferenceMetadata='+JSON.stringify(window.reportReferenceMetadata||{}).replace(/</g,'\\u003c')+';'
          : '';
        const readLoader='window.reportReadTracks=read=>window.reportExpandTrackPayload(read?.track_data)||null;';
        const runtime=sharedRuntime+genomicRuntime+readRuntime+readLoader+'Promise.resolve(renderReadTracks(document.querySelector("main"),'+payload+')).then(()=>{const graph=document.querySelector(".read-density-chart"),current='+current+';if(graph)return Plotly.react(graph,current.data,current.layout,{responsive:true,displaylogo:false}).then(()=>graph.reportResizeLayout?.());});';
        const html='<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+escape(title)+'</title><style id="report-visualization-style">'+sharedStyle+'body{margin:20px;font-family:Arial;color:#14263c}h1{text-align:center;font-size:22px;margin:24px 0;font-weight:700}.read-density-panel>h3{display:none}.read-sequence-controls{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin:12px 0}button,input,select{padding:6px}.note{font-size:13px;color:#65788c}</style></head><body><h1>'+escape(title)+'</h1><main></main><script>'+bundle.replace(/<\/script/gi,'<\\/script')+'<\/script><script>'+runtime.replace(/<\/script/gi,'<\\/script')+'<\/script></body></html>';
        const filename=title.replace(/[^a-zA-Z0-9_-]+/g,'-').replace(/^-|-$/g,'').slice(0,160)||'plot';
        save(new Blob([html],{type:'text/html;charset=utf-8'}),filename+'.html');return;
      }
      const figure=JSON.parse(JSON.stringify({data:graph.data,layout:graph.layout}));
      cleanStatistics(figure.layout);
      includePopulationMedians(figure.layout);
      const composition=graph.closest('.read-composition-layout');
      if(composition&&figure.data.some(trace=>trace.type==='pie')) {
        const rows=[...composition.querySelectorAll('.read-composition-legend li')];
        for(const trace of figure.data.filter(trace=>trace.type==='pie')) {
          trace.showlegend=true;trace.textinfo='none';trace.domain={x:[0,.48],y:[.1,.9]};
          trace.labels=trace.labels.map((label,index)=>{
            const percentage=rows[index]?.querySelector('strong')?.textContent.trim();
            return label+(percentage?' — '+percentage:'');
          });
        }
        figure.layout.showlegend=true;
        figure.layout.margin={l:20,r:20,t:90,b:20};
        figure.layout.legend={x:.55,y:.5,xanchor:'left',yanchor:'middle',orientation:'v',font:{size:14}};
        for(const annotation of figure.layout.annotations||[]) {
          if((annotation.xref||'paper')==='paper'&&(annotation.yref||'paper')==='paper'&&annotation.x===.5&&annotation.y===.5)
            Object.assign(annotation,{x:.24,y:.5,xanchor:'center',yanchor:'middle',align:'center'});
        }
      }
      delete figure.layout.width;delete figure.layout.height;figure.layout.autosize=true;
      figure.layout.margin={...figure.layout.margin,t:Math.max(12,figure.layout.margin?.t||0)};
      figure.layout.title={text:''};
      const payload=JSON.stringify(figure).replace(/</g,'\\u003c');
      const scaleRuntime=figure.layout.meta?.barcodeLengthScale&&window.reportBarcodeScaleUI
        ? '('+window.reportBarcodeScaleUI.toString()+')(document.body,document.getElementById("plot"));' : '';
      const html='<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+escape(title)+'</title><style id="report-visualization-style">'+sharedStyle+'body{margin:16px;font-family:Arial}h2{font-size:18px;margin:0}#plot{width:100%;height:calc(100vh - 70px);min-height:500px}</style></head><body><main><section class="export-plot-card"><div class="report-section-heading"><h2>'+escape(title)+'</h2></div><div id="plot"></div></section></main><script>'+bundle.replace(/<\/script/gi,'<\\/script')+'<\/script><script>'+sharedRuntime+'const figure='+payload+';Plotly.newPlot("plot",figure.data,figure.layout,{responsive:true,displaylogo:false,scrollZoom:true}).then(()=>{'+scaleRuntime+'});<\/script></body></html>';
      const filename=title.replace(/[^a-zA-Z0-9_-]+/g,'-').replace(/^-|-$/g,'').slice(0,160)||'plot';
      save(new Blob([html],{type:'text/html;charset=utf-8'}),filename+'.html');return;
    }
    const svg=await snapshot(graph);
    const width=Number(svg.getAttribute('width'))||svg.viewBox.baseVal.width;
    const height=Number(svg.getAttribute('height'))||svg.viewBox.baseVal.height;
    if (!(width>0 && height>0)) throw Error('Graph dimensions are unavailable.');
    const measure=document.createElement('canvas').getContext('2d');measure.font='600 14px Arial';
    const lines=[];let line='';
    for(const word of figureTitle(graph).split(/\s+/)) {
      const candidate=line?line+' '+word:word;
      if(line && measure.measureText(candidate).width>width-32){lines.push(line);line=word;}
      else line=candidate;
    }
    if(line)lines.push(line);
    const headingHeight=38+Math.max(0,lines.length-1)*18;
    const outer=document.createElementNS(NS,'svg');
    outer.setAttribute('xmlns',NS);outer.setAttribute('width',width);outer.setAttribute('height',height+headingHeight);
    outer.setAttribute('viewBox',`0 0 ${width} ${height+headingHeight}`);
    const background=document.createElementNS(NS,'rect');
    background.setAttribute('width','100%');background.setAttribute('height','100%');background.setAttribute('fill','white');outer.appendChild(background);
    const title=document.createElementNS(NS,'text');title.setAttribute('x',width/2);title.setAttribute('y',25);
    title.setAttribute('class','export-figure-title');title.setAttribute('text-anchor','middle');
    title.setAttribute('font-family','Arial, sans-serif');title.setAttribute('font-size',14);
    title.setAttribute('font-weight',700);title.setAttribute('fill','#222222');
    lines.forEach((line,index)=>{
      const span=document.createElementNS(NS,'tspan');span.setAttribute('x',width/2);span.setAttribute('dy',index?18:0);span.textContent=line;title.appendChild(span);
    });
    outer.appendChild(title);svg.setAttribute('y',headingHeight);outer.appendChild(svg);
    const serialized=new XMLSerializer().serializeToString(outer);
    const filename=figureTitle(graph)
      .replace(/[^a-zA-Z0-9_-]+/g,'-').replace(/^-|-$/g,'').slice(0,160)||'telomere-graph';
    if(format==='svg') {save(new Blob([serialized],{type:'image/svg+xml;charset=utf-8'}),filename+'.svg');return;}
    const factor=Math.max(3,2400/width);
    const canvas=document.createElement('canvas');canvas.width=Math.ceil(width*factor);canvas.height=Math.ceil((height+headingHeight)*factor);
    const image=new Image(),url=URL.createObjectURL(new Blob([serialized],{type:'image/svg+xml;charset=utf-8'}));
    try {
      // Function: image.onerror.
      // Inputs: None; uses the current report/browser state.
      // Outputs: Rejects the image-export promise with the image-load error.
      await new Promise((resolve,reject)=>{image.onload=resolve;image.onerror=()=>reject(Error('PNG conversion failed. Try SVG instead.'));image.src=url;});
      const context=canvas.getContext('2d');if(!context)throw Error('Image export is unavailable in this browser.');
      context.drawImage(image,0,0,canvas.width,canvas.height);
      const blob=await new Promise(resolve=>canvas.toBlob(resolve,'image/png'));
      if(!blob)throw Error('PNG conversion failed. Try SVG instead.');save(blob,filename+'.png');
    } finally {URL.revokeObjectURL(url);}
  };
  window.reportExportGraph=exportGraph;
  // Plotly's camera omits page headings and external composition legends.
  // Use the shared complete-figure export for every report camera.
  const exportingGraphs = new WeakSet();
  const nativeGraphExport = async event => {
    const button=event.target.closest?.('.modebar-btn');
    const graph=button?.closest('.js-plotly-plot');
    if(!graph?.closest('main'))return;
    const camera=window.Plotly?.Icons?.camera?.path;
    if(!camera||![...button.querySelectorAll('path')].some(path=>path.getAttribute('d')===camera))return;
    event.preventDefault();event.stopImmediatePropagation();
    if(exportingGraphs.has(graph))return;
    exportingGraphs.add(graph);button.disabled=true;
    const status=graph.closest('section')?.querySelector('.graph-export-controls [role="status"]');
    if(status)status.textContent='Preparing image...';
    try {
      await exportGraph(graph,'png');
      if(status)status.textContent='Saved';
    } catch(error) {
      if(status)status.textContent=error.message||'Image export failed.';
    } finally {
      exportingGraphs.delete(graph);button.disabled=false;
    }
  };

  let exportMenuId=0;
  const closeExportMenus=except=>{
    document.querySelectorAll('.graph-export-controls').forEach(toolbar=>{
      if(toolbar===except)return;
      const toggle=toolbar.querySelector('.plot-export-toggle'),menu=toolbar.querySelector('.plot-export-menu');
      if(toggle)toggle.setAttribute('aria-expanded','false');
      if(menu)menu.hidden=true;
    });
  };
  // One reusable dropdown for every current and lazily created plot.
  const createExportDropdown=graph=>{
    const toolbar=document.createElement('div');toolbar.className='graph-export-controls';
    const toggle=document.createElement('button');toggle.type='button';toggle.className='plot-export-toggle';
    toggle.innerHTML='<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" aria-hidden="true"><path d="M12 3v12m-4-4 4 4 4-4M5 16v5h14v-5"/></svg><span>Export</span><svg width="10" height="10" viewBox="0 0 12 12" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><path d="m3 4 3 3 3-3"/></svg>';
    const menu=document.createElement('div');menu.className='plot-export-menu';menu.id='plot-export-'+(++exportMenuId);menu.hidden=true;menu.setAttribute('role','menu');menu.setAttribute('aria-label','Export plot');
    toggle.setAttribute('aria-haspopup','menu');toggle.setAttribute('aria-expanded','false');toggle.setAttribute('aria-controls',menu.id);
    const status=document.createElement('span');status.setAttribute('role','status');status.setAttribute('aria-live','polite');
    const items=[];
    for(const [format,label] of [['png','Save PNG'],['html','Save interactive HTML']]) {
      const item=document.createElement('button');item.type='button';item.textContent=label;item.setAttribute('role','menuitem');item.tabIndex=-1;
      if(format==='html'&&graph.matches('svg.km-interval')){item.disabled=true;item.title='Interactive HTML is available for Plotly charts.';}
      item.onclick=async()=>{
        if(exportingGraphs.has(graph))return;
        exportingGraphs.add(graph);closeExportMenus();toggle.disabled=true;status.textContent='Preparing export...';
        try{await exportGraph(graph,format);status.textContent='Saved';setTimeout(()=>{if(status.textContent==='Saved')status.textContent='';},2500);}
        catch(error){status.textContent=error.message||'Export failed. Please retry.';}
        finally{exportingGraphs.delete(graph);toggle.disabled=false;toggle.focus();}
      };
      items.push(item);menu.appendChild(item);
    }
    const open=()=>{closeExportMenus(toolbar);status.textContent='';menu.hidden=false;toggle.setAttribute('aria-expanded','true');};
    toggle.onclick=()=>{if(menu.hidden)open();else closeExportMenus();};
    toggle.onkeydown=event=>{
      if(event.key==='ArrowDown'||event.key==='ArrowUp'){
        event.preventDefault();open();const enabled=items.filter(item=>!item.disabled);(event.key==='ArrowUp'?enabled.at(-1):enabled[0])?.focus();
      }
    };
    menu.onkeydown=event=>{
      const enabled=items.filter(item=>!item.disabled),index=enabled.indexOf(document.activeElement);
      if(['ArrowDown','ArrowUp','Home','End'].includes(event.key)){
        event.preventDefault();const target=event.key==='Home'?0:event.key==='End'?enabled.length-1:(index+(event.key==='ArrowDown'?1:-1)+enabled.length)%enabled.length;enabled[target]?.focus();
      }else if(event.key==='Tab')closeExportMenus();
    };
    toolbar.appendChild(toggle);toolbar.appendChild(menu);toolbar.appendChild(status);
    return toolbar;
  };
  window.reportCreateExportDropdown=createExportDropdown;
  const outsideExportClick=event=>{if(!event.target.closest?.('.graph-export-controls'))closeExportMenus();};
  const exportEscape=event=>{
    if(event.key!=='Escape')return;
    const active=document.activeElement?.closest('.graph-export-controls');closeExportMenus();active?.querySelector('.plot-export-toggle')?.focus();
  };
  const attach = graph => {
    if(attached.has(graph) || !graph.parentNode || !graph.closest('main')) return;
    attached.add(graph);
    const composition=graph.closest('.read-composition-layout');
    const previous=(composition||graph).previousElementSibling;
    if(previous?.classList.contains('graph-export-controls'))previous.remove();
    const toolbar=createExportDropdown(graph);
    const section=graph.closest('section');
    const heading=section?.querySelector(section.classList.contains('read-density-panel')?'h3':'h2,h3');
    if(heading&&section.querySelectorAll('.js-plotly-plot,svg.km-interval').length===1){
      let row=heading.closest('.histogram-heading,.report-section-heading,.overview-panel-header');
      if(!row){row=document.createElement('div');row.className='report-section-heading';heading.before(row);row.appendChild(heading);}
      row.appendChild(toolbar);
    }else{
      const row=document.createElement('div');row.className='report-section-heading';
      const label=document.createElement('h3');label.textContent=graph.layout?.title?.text||graph.getAttribute('aria-label')||'Plot';
      row.appendChild(label);row.appendChild(toolbar);(composition||graph).before(row);
    }
  };
  // Function: scan.
  // Inputs: root (DOM/data root)
  // Outputs: Finds relevant report elements and attaches this feature once per element.
  const scan = root => {
    if(root.nodeType!==1 && root!==document) return;
    if(root.matches?.('.js-plotly-plot,svg.km-interval')) attach(root);
    root.querySelectorAll('.js-plotly-plot,svg.km-interval').forEach(attach);
  };
  let observer;
  // Function: window.reportGraphExportCleanup.
  // Inputs: None; uses the current report/browser state.
  // Outputs: Disconnects the observer and removes generated graph-export controls.
  window.reportGraphExportCleanup=()=>{
    observer?.disconnect();
    document.removeEventListener('click',nativeGraphExport,true);
    document.removeEventListener('click',outsideExportClick);
    document.removeEventListener('keydown',exportEscape);
    document.querySelectorAll('.graph-export-controls').forEach(toolbar=>toolbar.remove());
  };
  // Function: start.
  // Inputs: None; uses the current report/browser state.
  // Outputs: Initializes this report feature and registers its event listeners.
  const start = () => {
    document.addEventListener('click',nativeGraphExport,true);
    document.addEventListener('click',outsideExportClick);
    document.addEventListener('keydown',exportEscape);
    document.querySelectorAll('.graph-export-controls').forEach(toolbar=>toolbar.remove());
    scan(document);
    observer=new MutationObserver(records=>records.forEach(record=>{
      if(record.type==='attributes')scan(record.target);
      else record.addedNodes.forEach(scan);
    }));
    observer.observe(document.body,{childList:true,subtree:true,attributes:true,attributeFilter:['class']});
  };
  if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',start,{once:true});else start();
})();
