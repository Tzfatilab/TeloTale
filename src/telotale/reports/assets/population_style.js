/* Shared visual conventions for fitted populations; independent of fitting. */
(() => {
  'use strict';
  const colors=window.reportVisualizationTheme.population;
  const fillColor=(role,alpha=.08)=>{
    const hex=colors[role].slice(1);
    return 'rgba('+[0,2,4].map(i=>parseInt(hex.slice(i,i+2),16)).join(',')+','+alpha+')';
  };
  window.reportPopulationStyle=Object.freeze({
    colors,fillColor,
    alignLengthLayout(layout) {
      // Equal figure rows and bottom padding give the paired plots one baseline.
      layout.height=620;
      layout.margin={...layout.margin,b:110,autoexpand:false};
      layout.yaxis={...layout.yaxis,domain:[0,1]};
      layout.legend={...layout.legend,orientation:'h',y:-.14,yanchor:'top'};
    },
    positionMedians(layout,width) {
      const summaries=layout.meta?.twoPopulationSummary;
      if(!summaries?.length)return;
      const range=layout.xaxis?.range;
      if(!range||!(range[1]>range[0]))return;
      const available=Math.max(200,width-(layout.margin?.l||55)-(layout.margin?.r||20));
      const wrap=available<600;
      const labels=summaries.map((c,k)=>(k===0?'Shorter':'Longer')+' median: '+(c.median/1000).toFixed(2)+' kb');
      const widths=labels.map(text=>wrap?110:text.length*6.8);
      const actual=summaries.map(c=>(c.median-range[0])/(range[1]-range[0])*available);
      const centers=actual.map((x,k)=>Math.max(widths[k]/2+2,Math.min(available-widths[k]/2-2,x)));
      const gap=(widths[0]+widths[1])/2+12;
      if(centers[1]-centers[0]<gap){
        const middle=(centers[0]+centers[1])/2;
        centers[0]=Math.max(widths[0]/2+2,Math.min(middle-gap/2,available-widths[1]/2-gap-2));
        centers[1]=centers[0]+gap;
      }
      layout.yaxis={...layout.yaxis,domain:[0,1]};
      layout.margin={...layout.margin,t:wrap?60:44};
      (layout.annotations||[]).filter(a=>a.name==='population-median-value').forEach((annotation,k)=>{
        Object.assign(annotation,{xref:'x',x:summaries[k].median,xshift:centers[k]-actual[k],
          yref:'paper',y:1.025,xanchor:'center',yanchor:'bottom',
          text:(k===0?'Shorter':'Longer')+' median:'+(wrap?'<br>':' ')+'<b>'+(summaries[k].median/1000).toFixed(2)+' kb</b>'});
      });
    },
    positionCutoff(layout) {
      if(!layout.meta?.twoPopulationSummary)return;
      const cutoff=(layout.shapes||[]).find(s=>s.name==='short-telomere-cutoff'&&s.xref==='x');
      if(!cutoff)return;
      for(const annotation of layout.annotations||[])if(annotation.name==='short-telomere-cutoff-label'){
        Object.assign(annotation,{xref:'x',yref:'paper',x:cutoff.x0,y:.985,xanchor:'left',yanchor:'top',xshift:5,yshift:0,
          bgcolor:'rgba(255,255,255,0.9)',font:{...annotation.font,size:11}});
      }
      cutoff.y1=1;
    },
    componentLine:Object.freeze({width:2.2,dash:'solid'}),
    combinedLine:Object.freeze({width:1.6,dash:'dash'}),
    medianLine:Object.freeze({width:1,dash:'dash'}),
    medianDashes:Object.freeze(['dash','longdash']),
    annotationSeparation:.3
  });
})();
