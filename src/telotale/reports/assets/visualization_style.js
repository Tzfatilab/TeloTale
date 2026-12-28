/* Permanent presentation layer. Numeric arrays and scientific settings are untouched. */
(function installVisualization() {
  'use strict';
  window.reportInstallVisualization=installVisualization;
  if(window.reportVisualization)return;
  const theme=window.reportVisualizationTheme;
  const semantic=role=>theme.semantic[role];
  const rgba=(hex,alpha=.08)=>'rgba('+[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)).join(',')+','+alpha+')';
  const category=label=>{
    let hash=0;for(const char of String(label))hash=(hash*131+char.codePointAt(0))%2147483647;
    return {color:theme.categorical[hash%theme.categorical.length],symbol:theme.symbols[(hash*17+Math.floor(hash/theme.categorical.length))%theme.symbols.length]};
  };
  const roleOf=trace=>{
    if(trace.meta?.visualRole)return trace.meta.visualRole;
    const name=String(trace.name||'');
    if(/^(?:Total read length|Read length)/i.test(name))return 'read_length';
    if(/^(?:Running median|Mean$|IQR$|Median and interquartile)/i.test(name))return 'summary';
    if(/^Density with mismatches/i.test(name))return 'mismatch_density';
    if(/^Mismatch(?: extension)?$/i.test(name))return 'mismatch';
    if(/^Density \+ TSQ|^TSQ(?:$| )/.test(name))return 'tsq';
    if(/^Density \+ TVR|^TVR-inclusive/.test(name))return 'tvr';
    if(/^Telomere density/.test(name))return 'density';
    if(/^Telomere \(canonical\)|Canonical$/.test(name))return 'canonical';
    if(/^Telomere length \(/i.test(name))return /mismatch/i.test(name)?'mismatch':'canonical';
    if(/^Mapping|^Mapped|^Genome alignment/i.test(name))return 'mapping';
    if(/^Sub-telomere|^Outside called/i.test(name))return 'genomic_context';
    if(/^Unassigned/i.test(name))return 'unassigned';
    if(/^(?:Kaplan|KM estimate|Survival)/i.test(name))return 'km';
    if(/^Telomeric reads(?:$| by)/i.test(name))return 'measured';
    return null;
  };
  const readLengthStyle=role=>{
    const {opacity,mode,marker,...line}=theme.readLength[role];
    return {line:{...line},opacity,mode,...(marker?{marker:{...marker,line:{...marker.line}}}:{})};
  };
  const readLengthRole=trace=>{
    const name=String(trace.name||'');
    if(name==='Total read length')return 'read';
    if(/^Telomere length \(/i.test(name))return 'telomere';
    if(name==='Running median telomere length')return 'median';
    return null;
  };
  const singleReadSemantic=role=>theme.singleRead.semantic[role]||semantic(role);
  const singleReadMotifColor=(label,fallback)=>label==='Canonical'||label.endsWith(' (canonical)')?singleReadSemantic('canonical'):
    label==='Mismatch'?singleReadSemantic('mismatch'):label==='Unassigned bases'?singleReadSemantic('unassigned'):fallback;
  const sequenceInk=color=>{
    const rgb=[1,3,5].map(i=>parseInt(color.slice(i,i+2),16)/255).map(v=>v<=.04045?v/12.92:((v+.055)/1.055)**2.4);
    const luminance=rgb.reduce((sum,v,i)=>sum+v*[.2126,.7152,.0722][i],0);
    return 1.05/(luminance+.05)>=4.5?'#FFFFFF':'#000000';
  };
  window.reportSingleReadStyle={semantic:singleReadSemantic,motifColor:singleReadMotifColor,nucleotides:theme.singleRead.nucleotides,sequenceInk};
  const titleText=value=>typeof value==='string'?value:value?.text||'';
  const prepare=(data,layout={})=>{
    const distribution=/telomere length/i.test(titleText(layout.xaxis?.title))&&!/barcode/i.test(titleText(layout.xaxis?.title));
    const methylation=/fraction modified|methylation/i.test(titleText(layout.yaxis?.title)+' '+titleText(layout.title));
    const chromosomeComparison=layout.meta?.plotFamily==='chromosomeComparison'||
      (titleText(layout.xaxis?.title)==='Chromosome'&&data.some(t=>t.name==='Individual reads')&&data.some(t=>t.name==='IQR'));
    const styled=data.map(trace=>{
      const t={...trace};
      const role=roleOf(t),color=role?(t.meta?.singleReadVisual?singleReadSemantic(role):semantic(role)):null;
      const population=t.meta?.twoPopulationRole;
      if(chromosomeComparison){
        // This plot family keeps its blue read/mean/IQR hierarchy instead of
        // inheriting generic measured-data and summary colors.
        const colors=theme.chromosomeComparison;
        if(t.name==='Individual reads')t.marker={...t.marker,color:colors.read,opacity:colors.readOpacity,line:{...t.marker?.line,width:0}};
        if(t.name==='Mean')t.marker={...t.marker,color:colors.mean};
        if(t.name==='IQR')t.error_y={...t.error_y,color:colors.iqr};
      }else if(distribution&&['bar','histogram'].includes(t.type)){
        t.marker={...t.marker,color:theme.population.observed,line:{width:0}};
      }else if(t.type==='heatmap'){
        let low=Infinity,high=-Infinity;
        for(const row of t.z||[])for(const v of row||[])if(typeof v==='number'&&Number.isFinite(v)){low=Math.min(low,v);high=Math.max(high,v);}
        t.colorscale=low<0&&high>0?theme.diverging:theme.sequential;
        t.colorbar={...t.colorbar,tickfont:{...t.colorbar?.tickfont,size:11,color:theme.font.color}};
      }else if(t.type==='pie'){
        t.marker={...t.marker,line:{color:theme.population.background,width:1.2}};
        // Counts and named legend entries remain the authoritative non-color key.
        t.hoverlabel={bgcolor:'#FFFFFF',font:{color:theme.font.color}};
      }else if(color&&!population){
        if(t.line&&t.line.width!==0)t.line={...t.line,color};
        if(t.marker&&!Array.isArray(t.marker.color))t.marker={...t.marker,color,line:{...t.marker.line,color,width:t.type==='bar'?0:Math.max(1,t.marker.line?.width||0)}};
        if(t.fill&&t.fill!=='none'&&!t.meta?.singleReadVisual)t.fillcolor=t.fill==='toself'?color:rgba(color);
        if(['density','mismatch_density'].includes(role))t.line={...t.line,dash:'solid'};
        if(/scatter/.test(t.type||'scatter')&&/lines/.test(t.mode||'')&&['canonical','mismatch','tvr','tsq','read_length','summary','km'].includes(role)){
          const index=['canonical','mismatch','tvr','tsq','read_length','summary','km'].indexOf(role);
          t.line={...t.line,dash:t.meta?.preserveVisualForm?'solid':theme.dashes[index%theme.dashes.length]};
        }
        // Neutral text stays readable even when an event color meets graphical contrast only.
        t.hoverlabel={bgcolor:'#FFFFFF',bordercolor:color,font:{color:theme.font.color}};
      }else if(methylation&&!population&&t.name){
        const style=category(t.name);t.marker={...t.marker,color:style.color,symbol:style.symbol,opacity:.85,line:{color:style.color,width:1}};
      }
      const lengthRole=data.some(trace=>trace.name==='Total read length')?readLengthRole(t):null;
      if(lengthRole&&/lines/.test(t.mode||'')){
        // Preserve connected traces, missing values, links and all coordinates.
        Object.assign(t,readLengthStyle(lengthRole));
        if(lengthRole!=='telomere')delete t.marker;
        t.hoverlabel={bgcolor:'#FFFFFF',bordercolor:t.line.color,font:{color:theme.font.color}};
      }
      return t;
    });
    const result={...layout,font:{...layout.font,...theme.font},colorway:theme.categorical,paper_bgcolor:'#FFFFFF',plot_bgcolor:'#FFFFFF',
      hoverlabel:{...layout.hoverlabel,bgcolor:'#FFFFFF',font:{family:theme.font.family,size:12,color:theme.font.color}}};
    for(const key of Object.keys(layout))if(/^[xy]axis\d*$/.test(key)){
      const axis=layout[key];if(!axis)continue;
      result[key]={...axis,tickfont:{...axis.tickfont,family:theme.font.family,size:11,color:theme.font.color},
        title:{...(typeof axis.title==='string'?{text:axis.title}:axis.title),font:{family:theme.font.family,size:13,color:theme.font.color}},
        gridcolor:theme.population.grid,linecolor:theme.population.observedEdge};
    }
    result.legend={...layout.legend,font:{...layout.legend?.font,family:theme.font.family,size:11,color:theme.font.color}};
    return {data:styled,layout:result};
  };
  const installed=new WeakSet();
  const install=plotly=>{
    if(!plotly||installed.has(plotly))return;installed.add(plotly);
    for(const method of ['newPlot','react']){
      const original=plotly[method];
      plotly[method]=function(graph,data,layout,config){
        if(!Array.isArray(data))return original.apply(this,arguments);
        const styled=prepare(data,layout);
        return original.call(this,graph,styled.data,styled.layout,{...config,displaylogo:false,displayModeBar:config?.displayModeBar===false?false:'hover'});
      };
    }
  };
  window.reportVisualization={theme,semantic,category,rgba,readLengthStyle,readLengthRole,prepare,install};
  install(window.Plotly);
})();
