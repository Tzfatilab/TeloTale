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
    const valid = interval?.convention==='zero_based_half_open' && interval.space==='reference' && integer(start) && integer(end) && start < end && local && end <= (local.local_length || local.length);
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
    return {records,alignment,local,assembly,valid,queryValid,start,end,bands,location,url,
      reversed:valid && (start+end)/2 > local.length/2};
  };
  window.buildGenomicMapping = (model, read, plotHeight) => {
    const {alignment,local,assembly,valid,start,end,bands,location,url,reversed} = model;
    const traces=[],shapes=[],annotations=[];
    const top=(valid?205:130)/plotHeight;
    const annotation = (x,y,text,extra={}) => annotations.push({xref:'paper',yref:'paper',x,y,
      xanchor:'left',yanchor:'middle',showarrow:false,text,font:{size:12,color:'#172C48'},...extra});
    shapes.push({type:'rect',xref:'paper',yref:'paper',x0:0,x1:1,y0:0,y1:top,
      fillcolor:'#F3F6FC',line:{color:'#DDE5EF',width:1},layer:'below'});
    shapes.push({type:'line',xref:'paper',yref:'paper',x0:.77,x1:.77,y0:12/plotHeight,y1:(valid?185:112)/plotHeight,line:{color:'#DAE3EF',width:1}});
    annotation(.015,(valid?183:108)/plotHeight,'<b>Genomic mapping</b>',{font:{size:17,color:'#172C48'}});
    if (!alignment) {
      annotation(.02,65/plotHeight,'No mapped alignment exported.');
      return {traces,shapes,annotations,axes:{}};
    }
    const interval=alignment.normalized;
    const ref=escape(local?.name || alignment.reference);
    annotation(.015,(valid?116:82)/plotHeight,'<b>'+ref+'</b>');
    const info=[];
    if(location) info.push('<b>'+escape(location)+'</b>');
    info.push(escape(assembly?.name || (local ? 'Local reference' : 'Reference metadata unavailable')));
    if(assembly?.accession)info.push(escape(assembly.accession));
    if(valid)info.push(escape(local.accession || alignment.reference)+':<br>'+count(start+1)+'–'+count(end));
    else if(interval?.convention==='zero_based_half_open' && interval.space==='reference' && integer(interval.start) && integer(interval.end) && interval.end>interval.start)info.push('Local coordinates: '+count(interval.start+1)+'–'+count(interval.end)+' bp');
    else info.push('Reference coordinate convention unavailable');
    if(valid) info.push('Reference span:<br>'+count(end-start)+' bp');
    const query=alignment.query_interval;
    if(model.queryValid)info.push('Aligned read span:<br>'+count(query.end-query.start)+' bp');
    if(url)info.push('<a href="'+escape(url)+'" target="_blank">View region in NCBI ↗</a>');
    annotation(.8,(valid?174:108)/plotHeight,info.join('<br>'),{align:'left',yanchor:'top',font:{size:12,color:'#172C48'}});
    const q=alignment.query_interval;
    const mapped=model.queryValid ? q.end-q.start : null;
    const badges=[mapped==null ? 'Read mapping: unavailable' : 'Read mapping: '+(mapped/1000).toFixed(2)+' / '+(read.length/1000).toFixed(2)+' kb ('+(100*mapped/read.length).toFixed(1)+'%)',
      'Strand: '+escape(alignment.strand || 'unavailable'), 'MAPQ: '+(alignment.mapq==null?'unavailable':count(alignment.mapq))];
    const cigar=alignment.cigar;
    badges.push('CIGAR: '+escape(cigar ? cigar.length>24?cigar.slice(0,21)+'…':cigar : 'unavailable'));
    const badgeStyle={bgcolor:'#E6ECF6',borderpad:5,font:{size:11,color:'#172C48'}};
    annotation(.015,54/plotHeight,badges[0],badgeStyle);
    badges.slice(1).forEach((label,i)=>annotation(.015+i*.19,30/plotHeight,label,
      {...badgeStyle,hovertext:i===2&&cigar?'Full CIGAR: '+escape(cigar):undefined}));
    const notes=[];
    if(assembly?.cytoband_source?.startsWith('https://ftp.ncbi.nlm.nih.gov/pub/gdp/') && bands.length)notes.push('<a href="'+escape(assembly.cytoband_source)+'" target="_blank">NCBI cytobands ↗</a>');
    else notes.push(escape(local?.source || 'No sequence length; scale unavailable'));
    if(reversed)notes.push('Reverse display orientation');
    if(valid && end-start < local.length*.005)notes.push('Marker enlarged for visibility');
    if(local?.topology)notes.push(local.topology==='circular'?'Circular sequence; linearized at reference origin':escape(local.topology));
    annotation(.015,7/plotHeight,notes.join(' · '),{font:{size:10,color:'#53677E'}});
    if(!valid)return {traces,shapes,annotations,axes:{}};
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
    return {traces,shapes,annotations,axes:{xaxis3:{domain:[.13,.74],range:reversed?[length,0]:[0,length],anchor:'y3',fixedrange:true,
      showgrid:false,zeroline:false,showticklabels:false,showline:false},
      yaxis3:{domain:[77/plotHeight,153/plotHeight],range:[0,1],anchor:'x3',fixedrange:true,
      showgrid:false,zeroline:false,showticklabels:false,showline:false}}};
  };
  window.genomicConnector = (layout, model) => {
    const q=model.alignment?.query_interval;
    if(!model.valid||!model.queryValid||!q||!layout.xaxis2||!layout.xaxis3||!layout.yaxis3)return [];
    const read=layout.xaxis2,genome=layout.xaxis3,ry=layout.yaxis2,gy=layout.yaxis3;
    if(q.end/1000<Math.min(...read.range)||q.start/1000>Math.max(...read.range))return [];
    const px=(axis,v)=>(axis._offset+axis.l2p(v)-layout._size.l)/layout._size.w;
    const py=(axis,v)=>1-(axis._offset+axis.l2p(v)-layout._size.t)/layout._size.h;
    const a=px(read,Math.max(Math.min(...read.range),q.start/1000));
    const b=px(read,Math.min(Math.max(...read.range),q.end/1000));
    const queryReverse=(model.alignment.query_strand==='-') !== Boolean(model.local.reverse);
    const c=px(genome,queryReverse?model.end:model.start),d=px(genome,queryReverse?model.start:model.end);
    const y=py(ry,-.15),z=py(gy,.75);
    return [{name:'genomic-connector',type:'path',xref:'paper',yref:'paper',
      path:`M ${a},${y} L ${c},${z} L ${d},${z} L ${b},${y} Z`,layer:'below',
      fillcolor:tint(.065),line:{color:tint(.35),width:.6}}];
  };
})();
