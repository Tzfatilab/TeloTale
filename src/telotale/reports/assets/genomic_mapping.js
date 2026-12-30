/* Exact reference coordinates and an independent genomic axis for read figures. */
(function installGenomicMapping() {
  window.reportInstallGenomicMapping = installGenomicMapping;
  const escape = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const integer = value => Number.isSafeInteger(value) && value >= 0;
  const count = value => Number(value).toLocaleString('en-US');
  const blue = window.reportSingleReadStyle?.semantic('mapping') || '#276BD1';
  const tint = opacity => window.reportVisualization?.rgba(blue,opacity) || 'rgba(39,107,209,'+opacity+')';
  const stains = {gneg:'#F1F1F8',gpos25:'#D7DAE5',gpos50:'#A9B1BF',gpos75:'#6E7788',gpos100:'#292C3A',acen:'#EAB8C7',gvar:'#DDE0EA',stalk:'#BBC2D0'};
  window.reportGenomicMapping = (read, data, index=0) => {
    const records = (data.alignments || []).filter(a => a.reference && a.reference !== '*');
    const alignment = records[index] || records[0];
    const metadata = window.reportReferenceMetadata || {};
    const binding = metadata.sequences?.[alignment?.reference];
    const local = binding?.sequence_key ? {...metadata.chromosomes?.[binding.sequence_key],...binding} : binding;
    const interval = alignment?.normalized;
    let start = interval?.start, end = interval?.end;
    const referenceValid = interval?.convention==='zero_based_half_open' && interval.space==='reference' && integer(start) && integer(end) && start < end && (!local || end <= (local.local_length || local.length));
    const valid = referenceValid && Boolean(local);
    const q=alignment?.query_interval;
    const queryValid=q?.space==='nanotel_analyzed_read' && q.convention==='zero_based_half_open' && integer(q.start) && integer(q.end) && q.end>q.start && q.end<=read.length;
    if (valid && local.accession) {
      [start,end] = local.reverse ? [local.offset+local.local_length-end,local.offset+local.local_length-start]
        : [local.offset+start,local.offset+end];
    }
    const assembly = local?.accession ? metadata.assembly : {};
    const bands = valid ? (local.bands || []) : [];
    const matchedBands = bands.filter(b => b.start < end && b.end > start).map(b=>b.name);
    const uniqueBands=[...new Set(matchedBands)];
    const location = uniqueBands.length>1 ? uniqueBands[0]+'\u2013'+uniqueBands.at(-1) : uniqueBands[0]||'';
    let url = null;
    if (valid && /^GC[AF]_\d+\.\d+$/.test(assembly?.accession || '') && /^[A-Za-z_]+\d+\.\d+$/.test(local.accession || '')) {
      url = 'https://www.ncbi.nlm.nih.gov/genome/gdv/browser/?'+new URLSearchParams({acc:assembly.accession,chr:local.accession,from:String(start+1),to:String(end)});
    }
    return {records,alignment,local,assembly,valid,referenceValid,queryValid,start,end,bands,location,url,
      ideogram:Boolean(valid && url && bands.length), heading:alignment?183:68, reservedHeight:alignment?265:150,
      reversed:valid && (start+end)/2 > local.length/2};
  };
  // Shared text layout for the reference panel and selected-alignment row.
  // Coordinates, traces and connector geometry are supplied by the existing model.
  const mappingMetadata = (model, read, plotHeight, panelX, panelWidth) => {
    const {alignment,local,assembly,start,end,location,url,reversed}=model;
    const compact=!model.ideogram, endX=compact?.64:.75;
    const labelY=compact?42:54, valueY=compact?21:30;
    const annotations=[],shapes=[];
    const text=(x,y,value,extra={})=>annotations.push({xref:'paper',yref:'paper',x:panelX(x),y:y/plotHeight,
      xanchor:'left',yanchor:'middle',showarrow:false,text:value,font:{size:11,color:'#53677E'},...extra});
    const bounded=(x,y,value,width,bold=false,extra={})=>{
      const full=String(value), limit=Math.max(8,Math.floor(width/(bold?6.6:6)));
      const visible=full.length>limit?full.slice(0,limit-1)+'\u2026':full;
      text(x,y,bold?'<b>'+escape(visible)+'</b>':escape(visible),
        {hovertext:escape(full),font:{size:12,color:bold?'#172C48':'#53677E'},...extra});
    };
    const q=alignment.query_interval;
    const mapped=model.queryValid?q.end-q.start:null;
    const mappedValue=mapped==null?'Unavailable':count(mapped)+' bp of '+(read.length/1000).toFixed(2)+' kb ('+(100*mapped/read.length).toFixed(1)+'%)';
    const strand=alignment.strand==='-'?'Reverse (\u2212)':alignment.strand==='+'?'Forward (+)':'Unavailable';
    const columns=[{label:'Mapped read bases',value:mappedValue,weight:.32,
        hover:model.queryValid?'Read interval: '+count(q.start+1)+'\u2013'+count(q.end)+' bp':alignment.query_interval_reason},
      {label:'Strand',value:strand,weight:.20},
      {label:'MAPQ',value:alignment.mapq==null?'Unavailable':count(alignment.mapq),weight:.14},
      {label:'CIGAR',value:alignment.cigar||'Unavailable',weight:.34}];
    let x=.015;
    columns.forEach((column,index)=>{
      if(index)shapes.push({name:'mapping-text-separator',type:'line',xref:'paper',yref:'paper',
        x0:panelX(x-.012),x1:panelX(x-.012),y0:(valueY-10)/plotHeight,y1:(labelY+8)/plotHeight,
        line:{color:'#DAE3EF',width:1}});
      const width=(endX-.015)*column.weight*panelWidth-(index===3?34:20);
      text(x,labelY,column.label);
      bounded(x,valueY,column.value,width,true,{hovertext:escape(column.hover||column.value),
        font:{size:12,color:'#172C48',...(index===3?{family:'monospace'}:{})}});
      x+=(endX-.015)*column.weight;
    });
    const right=compact?.68:.79, valueX=compact?.81:.875;
    const name=String(local?.name||alignment.reference);
    const locus=location ? (/^[pq]/.test(location)?name.replace(/^chr/i,''):'')+location : name;
    bounded(right,183,'Reference locus \u00b7 '+locus,(.99-right)*panelWidth,true,
      {font:{size:15,color:'#172C48'}});
    const fields=[['Coordinates',model.referenceValid?count(start+1)+'\u2013'+count(end):'Unavailable'],
      ['Reference span',model.referenceValid?count(end-start)+' bp':'Unavailable']];
    if(url){
      if(assembly?.name)fields.push(['Assembly',assembly.name]);
      if(assembly?.accession)fields.push(['Assembly ID',assembly.accession]);
      if(local?.accession)fields.push(['Sequence ID',local.accession]);
    } else {
      fields.push(['Reference type','Local reference']);
      const length=local?.local_length||local?.length;
      if(integer(length)&&length>0)fields.push(['Sequence length',count(length)+' bp']);
    }
    fields.forEach(([label,value],index)=>{
      const y=149-index*25;
      text(right,y,label);
      bounded(valueX,y,value,(.99-valueX)*panelWidth,true);
    });
    if(url)text(right,17,'<a href="'+escape(url)+'" target="_blank">View region in NCBI \u2197</a>',{font:{size:12,color:blue}});
    const notes=[];
    if(model.ideogram && assembly?.cytoband_source?.startsWith('https://ftp.ncbi.nlm.nih.gov/pub/gdp/'))
      notes.push('<a href="'+escape(assembly.cytoband_source)+'" target="_blank">NCBI cytobands \u2197</a>');
    if(model.ideogram && reversed && model.bands.some(b=>b.arm==='q'))notes.push('q arm shown on the left');
    if(model.ideogram && end-start<local.length*.005)notes.push('Marker enlarged for visibility');
    if(local?.topology==='circular')notes.push('Circular sequence; linearized at reference origin');
    if(notes.length)text(.015,compact?3:7,notes.join(' \u00b7 '),{font:{size:10,color:'#53677E'}});
    return {annotations,shapes,copyPosition:{x:endX-.008,y:valueY}};
  };
  window.buildGenomicMapping = (model, read, plotHeight, panelLeft=0, panelRight=1, panelWidth=1400) => {
    const panelX = x => panelLeft + (panelRight-panelLeft)*x;
    const {alignment,local,assembly,valid,start,end,bands,location,url,reversed} = model;
    const traces=[],shapes=[],annotations=[];
    const compact=!model.ideogram;
    const top=(compact ? (alignment?205:90) : 205)/plotHeight;
    const annotation = (x,y,text,extra={}) => annotations.push({xref:'paper',yref:'paper',x:panelX(x),y,
      xanchor:'left',yanchor:'middle',showarrow:false,text,font:{size:12,color:'#172C48'},...extra});
    shapes.push({type:'rect',xref:'paper',yref:'paper',x0:panelLeft,x1:panelRight,y0:0,y1:top,
      fillcolor:'#F3F6FC',line:{color:'#DDE5EF',width:1},layer:'below'});
    if (!compact) shapes.push({type:'line',xref:'paper',yref:'paper',x0:panelX(.77),x1:panelX(.77),y0:12/plotHeight,y1:(valid?185:112)/plotHeight,line:{color:'#DAE3EF',width:1}});
    annotation(.015,model.heading/plotHeight,'<b>Genomic mapping</b>',{font:{size:17,color:'#172C48'}});
    if (!alignment) {
      annotation(.02,34/plotHeight,'No alignment available for this read.');
      return {traces,shapes,annotations,axes:{}};
    }
    const metadata=mappingMetadata(model,read,plotHeight,panelX,panelWidth);
    annotations.push(...metadata.annotations);shapes.push(...metadata.shapes);
    const copyPosition=metadata.copyPosition;
    if (compact) {
      annotation(.015,132/plotHeight,'<b>'+escape(alignment.reference)+'</b>',
        {hovertext:escape(alignment.reference),width:Math.max(80,panelWidth*.58),align:'left'});
      shapes.push({type:'line',xref:'paper',yref:'paper',x0:panelX(.655),x1:panelX(.655),
        y0:18/plotHeight,y1:160/plotHeight,line:{color:'#DAE3EF',width:1}});
      if(!model.referenceValid) {
        annotation(.015,86/plotHeight,'Reference coordinate convention unavailable');
        return {traces,shapes,annotations,copyPosition,axes:{}};
      }
      traces.push({type:'scatter',mode:'lines',xaxis:'x3',yaxis:'y3',
        x:[start,start,null,start,end,null,end,end],y:[.2,.8,null,.5,.5,null,.2,.8],
        line:{color:blue,width:2},showlegend:false,hoverinfo:'skip',
        meta:{singleReadVisual:true,preserveVisualForm:true}});
      annotation(.03,58/plotHeight,count(start+1));
      annotation(.62,58/plotHeight,count(end)+' bp',{xanchor:'right'});
      return {traces,shapes,annotations,copyPosition,axes:{
        xaxis3:{domain:[panelX(.03),panelX(.62)],range:[start,end],anchor:'y3',fixedrange:true,
          showgrid:false,zeroline:false,showticklabels:false,showline:false},
        yaxis3:{domain:[73/plotHeight,103/plotHeight],range:[0,1],anchor:'x3',fixedrange:true,
          showgrid:false,zeroline:false,showticklabels:false,showline:false}}};
    }
    const ref=escape(local?.name || alignment.reference);
    annotation(.015,116/plotHeight,'<b>'+ref+'</b>',{hovertext:ref,
      width:Math.max(65,panelWidth*.11),align:'left'});
    const length=local.length;
    const polygon=(x,y,color,name,hover)=>traces.push({type:'scatter',mode:'lines',xaxis:'x3',yaxis:'y3',x,y,
      fill:'toself',fillcolor:color,line:{color:'#75869E',width:.5},name,showlegend:false,
      hoveron:'fills',hovertemplate:hover+'<extra></extra>',meta:{singleReadVisual:true,preserveVisualForm:true}});
    // Rounded caps and a narrow, curved centromeric waist follow the NCBI
    // ideogram form. All x positions remain the supplied genomic coordinates.
    const halfHeight=.16, capWidth=length*.009;
    const waists=[];
    for(let i=1;i<bands.length;i++) {
      const a=bands[i-1],b=bands[i];
      if(a.stain==='acen'&&b.stain==='acen'&&a.arm==='p'&&b.arm==='q'&&a.end===b.start)
        waists.push({center:a.end,width:Math.min(a.end-a.start,b.end-b.start,length*.007)});
    }
    const heightAt=x=>{
      let height=halfHeight;
      const edge=Math.min(x,length-x);
      if(edge<capWidth)height*=Math.sqrt(Math.max(0,1-Math.pow(1-edge/capWidth,2)));
      for(const waist of waists)if(waist.width>0&&Math.abs(x-waist.center)<waist.width) {
        const t=Math.abs(x-waist.center)/waist.width;
        height*=.42+.58*(1-Math.pow(1-t,2));
      }
      return height;
    };
    const silhouette=(start,end)=>{
      const points=new Set([start,end]);
      // Sample the outline only; never move a cytoband's boundary or enlarge it.
      for(let i=1;i<24;i++)points.add(start+(end-start)*i/24);
      for(const origin of [0,length-capWidth])for(let i=0;i<=16;i++) {
        const x=origin+capWidth*i/16;if(x>start&&x<end)points.add(x);
      }
      for(const waist of waists)for(let i=-16;i<=16;i++) {
        const x=waist.center+waist.width*i/16;if(x>start&&x<end)points.add(x);
      }
      const x=[...points].sort((a,b)=>a-b),reverse=[...x].reverse();
      return {x:[...x,...reverse,x[0]],y:[...x.map(v=>.5+heightAt(v)),...reverse.map(v=>.5-heightAt(v)),.5+heightAt(x[0])]};
    };
    const body=silhouette(0,length);
    polygon(body.x,body.y,'#E5E7EF',ref,
      ref+'<br>1\u2013'+count(length)+' bp'+(local.topology?'<br>'+escape(local.topology):''));
    traces.at(-1).line={color:'#9DA5B6',width:.6};
    bands.forEach(b=>{
      const label=escape(b.name),hover=label+'<br>'+count(b.start+1)+'\u2013'+count(b.end)+' bp<br>Band length: '+count(b.end-b.start)+' bp';
      const band=silhouette(b.start,b.end);
      polygon(band.x,band.y,stains[b.stain]||'#DDE0EA',label,hover);
      traces.at(-1).line={color:'rgba(105,116,137,.22)',width:.3};
      traces.at(-1).meta.genomicBand=true;
    });
    // One fine outline unifies the bands without prominent internal borders.
    traces.push({type:'scatter',mode:'lines',xaxis:'x3',yaxis:'y3',x:body.x,y:body.y,
      line:{color:'#9DA5B6',width:.7},hoverinfo:'skip',showlegend:false,
      meta:{singleReadVisual:true,preserveVisualForm:true}});
    const marker=Math.max(end-start,length*.005),center=(start+end)/2;
    const left=Math.max(0,Math.min(length-marker,center-marker/2)),right=Math.min(length,left+marker);
    polygon([left,right,right,left,left],[.25,.25,.75,.75,.25],blue,'Mapped genomic interval',
      ref+'<br>'+count(start+1)+'–'+count(end)+' bp<br>Reference span: '+count(end-start)+' bp<br>Strand: '+escape(alignment.strand||'unavailable')+
      '<br>MAPQ: '+(alignment.mapq??'unavailable')+'<br>'+escape(assembly?.name||'Local reference'));
    const arms=new Map();
    bands.forEach(b=>{if(b.arm==='p'||b.arm==='q'){const a=arms.get(b.arm)||[b.start,b.end];arms.set(b.arm,[Math.min(a[0],b.start),Math.max(a[1],b.end)]);}});
    arms.forEach(([a,b],arm)=>annotations.push({xref:'x3',yref:'y3',x:(a+b)/2,y:.08,text:escape(arm),showarrow:false,font:{size:11,color:'#172C48'}}));
    return {traces,shapes,annotations,copyPosition,axes:{xaxis3:{domain:[panelX(.13),panelX(.74)],range:reversed?[length,0]:[0,length],anchor:'y3',fixedrange:true,
      showgrid:false,zeroline:false,showticklabels:false,showline:false},
      yaxis3:{domain:[77/plotHeight,153/plotHeight],range:[0,1],anchor:'x3',fixedrange:true,
      showgrid:false,zeroline:false,showticklabels:false,showline:false}}};
  };
  window.genomicConnector = (layout, model) => {
    const q=model.alignment?.query_interval;
    if(!model.referenceValid||!model.queryValid||!q||!layout.xaxis2||!layout.xaxis3||!layout.yaxis3)return [];
    const read=layout.xaxis2,genome=layout.xaxis3,ry=layout.yaxis2,gy=layout.yaxis3;
    if(q.end/1000<Math.min(...read.range)||q.start/1000>Math.max(...read.range))return [];
    // A compact interval shows exact boundaries, not a rescaled partial span.
    if(!model.ideogram && (q.start/1000<Math.min(...read.range)||q.end/1000>Math.max(...read.range)))return [];
    const px=(axis,v)=>(axis._offset+axis.l2p(v)-layout._size.l)/layout._size.w;
    const py=(axis,v)=>1-(axis._offset+axis.l2p(v)-layout._size.t)/layout._size.h;
    const a=px(read,Math.max(Math.min(...read.range),q.start/1000));
    const b=px(read,Math.min(Math.max(...read.range),q.end/1000));
    const queryReverse=(model.alignment.query_strand==='-') !== Boolean(model.local?.reverse);
    const c=px(genome,queryReverse?model.end:model.start),d=px(genome,queryReverse?model.start:model.end);
    const y=py(ry,-.15),z=py(gy,model.ideogram?.75:.5);
    return [{name:'genomic-connector',type:'path',xref:'paper',yref:'paper',
      path:`M ${a},${y} L ${c},${z} L ${d},${z} L ${b},${y} Z`,layer:'below',
      fillcolor:tint(.065),line:{color:tint(.35),width:.6}}];
  };
})();
