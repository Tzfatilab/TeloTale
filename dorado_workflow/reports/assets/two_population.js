/* Optional, on-demand two-Gaussian fit. No source calls or filters are changed. */
(() => {
  'use strict';
  const style=window.reportPopulationStyle, colors=style.colors;
  const componentColor=k=>k===0?colors.shorter:colors.longer;

  function fitTwoPopulation(input) {
    const values = input.filter(x => typeof x === 'number' && Number.isFinite(x) && x > 0).sort((a,b) => a-b);
    const n = values.length;
    if (n < 20) throw new Error('At least 20 measured, positive telomere lengths are required.');
    let center = 0, ss = 0;
    values.forEach((x,i) => {const d=x-center; center+=d/(i+1); ss+=d*(x-center);});
    const scale = Math.sqrt(ss/n);
    if (!(scale > 0)) throw new Error('The lengths have no variation; two components cannot be estimated.');
    // Collapse identical measurements with exact integer weights, never sample
    // or fit histogram bins. Standardization keeps EM numerically well scaled.
    const xs=[], counts=[];
    for (const v of values) {
      const x=(v-center)/scale;
      if (xs.length && x===xs[xs.length-1]) counts[counts.length-1]++;
      else {xs.push(x); counts.push(1);}
    }
    if (xs.length < 3) throw new Error('At least three distinct lengths are required.');
    const floor=1e-4; // SD floor: 1% of the observed overall SD, in standardized units.
    const quantile=p=>(values[Math.floor((n-1)*p)]-center)/scale;
    let best=null;
    for (const [q0,q1] of [[.2,.8],[.1,.6],[.4,.9],[.05,.95]]) {
      let means=[quantile(q0),quantile(q1)], variances=[1,1], weight=.5, previous=-Infinity, converged=false;
      for (let iteration=0;iteration<400;iteration++) {
        const mass=[0,0], sum=[0,0], squares=[0,0]; let likelihood=0;
        for (let i=0;i<xs.length;i++) {
          const x=xs[i], c=counts[i];
          const a=Math.log(weight)-.5*(Math.log(2*Math.PI*variances[0])+(x-means[0])**2/variances[0]);
          const b=Math.log(1-weight)-.5*(Math.log(2*Math.PI*variances[1])+(x-means[1])**2/variances[1]);
          const top=Math.max(a,b), ea=Math.exp(a-top), eb=Math.exp(b-top), r=ea/(ea+eb);
          likelihood+=c*(top+Math.log(ea+eb));
          for (let k=0;k<2;k++) {const w=c*(k===0?r:1-r);mass[k]+=w;sum[k]+=w*x;squares[k]+=w*x*x;}
        }
        if (!Number.isFinite(likelihood) || mass.some(m=>m<1e-8)) break;
        if (iteration>4 && Math.abs(likelihood-previous)/n<1e-6) {converged=true;break;}
        previous=likelihood;
        means=sum.map((s,k)=>s/mass[k]);
        variances=squares.map((s,k)=>Math.max(floor,s/mass[k]-means[k]**2));
        weight=mass[0]/n;
      }
      if (!converged || variances.some(v=>v<=floor*1.01) || Math.min(weight,1-weight)*n<5) continue;
      let likelihood=0;
      for (let i=0;i<xs.length;i++) {
        const a=Math.log(weight)-.5*(Math.log(2*Math.PI*variances[0])+(xs[i]-means[0])**2/variances[0]);
        const b=Math.log(1-weight)-.5*(Math.log(2*Math.PI*variances[1])+(xs[i]-means[1])**2/variances[1]);
        const top=Math.max(a,b);likelihood+=counts[i]*(top+Math.log(Math.exp(a-top)+Math.exp(b-top)));
      }
      if (!best || likelihood>best.likelihood) best={likelihood,components:means.map((m,k)=>({
        mean:center+m*scale,sd:Math.sqrt(variances[k])*scale,weight:k===0?weight:1-weight
      }))};
    }
    if (!best) throw new Error('A stable two-component fit could not be estimated. Try a larger population or use Original.');
    best.components.sort((a,b)=>a.mean-b.mean);
    return {n,components:best.components};
  }

  function cancel(plot) {plot.cancelTwoPopulation?.();}
  async function fit(lengths, plot) {
    const key=JSON.stringify(lengths);
    if (plot.twoPopulationCache?.key===key) return plot.twoPopulationCache.model;
    if (typeof Worker==='undefined') throw new Error('This browser cannot run the background fit. Use Original or a current browser.');
    const url=URL.createObjectURL(new Blob([
      'const fit='+fitTwoPopulation.toString()+';onmessage=e=>{try{postMessage({model:fit(e.data)});}catch(error){postMessage({error:error.message});}};'
    ],{type:'text/javascript'}));
    let worker;
    try {
      const model=await new Promise((resolve,reject)=>{
        worker=new Worker(url);
        const timer=setTimeout(()=>reject(new Error('The fit exceeded 60 seconds. Use Original or select fewer reads.')),60000);
        const fail=error=>{clearTimeout(timer);reject(error);};
        plot.cancelTwoPopulation=()=>fail(Object.assign(new Error('Fit cancelled'),{cancelled:true}));
        worker.onmessage=e=>{clearTimeout(timer);e.data.error?reject(new Error(e.data.error)):resolve(e.data.model);};
        worker.onerror=()=>fail(new Error('The background fit could not run in this browser. Use Original to continue.'));
        worker.postMessage(lengths);
      });
      plot.twoPopulationCache={key,model};
      return model;
    } finally {delete plot.cancelTwoPopulation;worker?.terminate();URL.revokeObjectURL(url);}
  }

  function prepareHistogram(base, lengths) {
    // Both distribution views share the same legend placement and spacing.
    base.layout.showlegend=true;
    base.layout.legend={orientation:'h',x:0,y:-.14,xanchor:'left',yanchor:'top',font:{size:11}};
    base.layout.margin={...base.layout.margin,l:55,r:20,t:12,b:78,autoexpand:true};
    base.layout.yaxis={...base.layout.yaxis,automargin:true};
    if(base.layout.yaxis.title&&typeof base.layout.yaxis.title==='object') {
      base.layout.yaxis.title={...base.layout.yaxis.title,standoff:8};
    }
    const original=base.data?.find(t=>t.type==='bar'||t.type==='histogram');
    if(!original)return null;
    let bar=original;
    if(original.type==='histogram') {
      // Table-filtered populations have no saved R bins. Define their bins
      // once, identically for Original and the model, rather than relying on
      // Plotly's implicit auto-binning in one view and different bins in another.
      const values=lengths.filter(x=>Number.isFinite(x)&&x>0);
      if(!values.length)return null;
      const low=values.reduce((a,b)=>Math.min(a,b),Infinity),high=values.reduce((a,b)=>Math.max(a,b),-Infinity);
      const bins=high===low?1:50, width=high===low?Math.max(1,low*.01):(high-low)/bins;
      const start=high===low?Math.max(0,low-width/2):low, counts=Array(bins).fill(0);
      values.forEach(x=>counts[Math.min(bins-1,Math.floor((x-start)/width))]++);
      bar={type:'bar',x:counts.map((_,i)=>start+(i+.5)*width),y:counts,width,
        name:'Observed reads',marker:original.marker,showlegend:false,
        hovertemplate:'Length: %{x:.0f} bp<br>%{y:.2f}<extra>Observed reads</extra>'};
      base.data[base.data.indexOf(original)]=bar;
      const menu=base.layout.updatemenus?.find(m=>m.buttons?.some(b=>b.label==='Read count'));
      if(menu)menu.buttons=[
        {label:'Read count',args:[{y:[counts]},{'yaxis.title.text':'Read count','yaxis.tickformat':',d','yaxis.ticksuffix':''},[0]]},
        {label:'Percentage',args:[{y:[counts.map(v=>v*100/values.length)]},{'yaxis.title.text':'Percentage (%)','yaxis.tickformat':'.1f','yaxis.ticksuffix':'%'},[0]]}
      ];
    }
    // Uniform neutral bars represent observed counts, never component assignments.
    bar.marker={...bar.marker,color:colors.observed,line:{width:0}};
    bar.hoverlabel={bgcolor:colors.observed,bordercolor:colors.observed,font:{color:colors.combined}};
    if(!Array.isArray(bar.x)||!bar.x.length||!Array.isArray(bar.y))return null;
    const widths=Array.isArray(bar.width)?bar.width:bar.x.map(()=>bar.width);
    const width=widths[0];
    if(!(width>0)||widths.some(w=>Math.abs(w-width)>width*1e-8))return null;
    const start=bar.x[0]-width/2,end=bar.x[bar.x.length-1]+width/2;
    // Use exactly the same axis domain in both views. Model tails must not
    // stretch the axis and make unchanged data appear to have moved.
    base.layout.xaxis={...base.layout.xaxis,range:[start,end],autorange:false};
    return {bar,width,start,end};
  }

  async function figure(lengths, base, plot) {
    const histogram=prepareHistogram(base,lengths);
    if(!histogram)throw new Error('Matching, equal-width observed histogram bins are unavailable.');
    const model=await fit(lengths,plot), {bar,width,start,end}=histogram;
    if(Math.abs(bar.y.reduce((a,b)=>a+b,0)-model.n)>1e-6)throw new Error('Histogram counts do not match the measured population.');
    const x=Array.from({length:601},(_,i)=>start+(end-start)*i/600);
    const curves=model.components.map(c=>x.map(v=>model.n*width*c.weight*Math.exp(-.5*((v-c.mean)/c.sd)**2)/(c.sd*Math.sqrt(2*Math.PI))));
    const total=x.map((_,i)=>curves[0][i]+curves[1][i]);
    const data=[JSON.parse(JSON.stringify(bar))];
    data[0].showlegend=true;data[0].name='Observed reads';data[0].legendrank=30;
    model.components.forEach((c,k)=>data.push({type:'scatter',x,y:curves[k],mode:'lines',
      name:k===0?'Shorter':'Longer',legendgroup:'component-'+k,legendrank:10+k,
      meta:{twoPopulationRole:'component'},
      line:{...style.componentLine,color:componentColor(k)},
      hoverlabel:{bgcolor:'#fff',bordercolor:componentColor(k),font:{color:componentColor(k)}},
      fill:'tozeroy',fillcolor:style.fillColor(k===0?'shorter':'longer'),
      hovertemplate:'Length: %{x:.0f} bp<br>Fitted value: %{y:.2f}<extra>Fitted component median: '+(c.mean/1000).toFixed(2)+' kb</extra>'}));
    // Draw the thin dashed sum without obscuring the solid colored components.
    data.push({type:'scatter',x,y:total,mode:'lines',name:'Combined',visible:'legendonly',
      legendgroup:'combined',legendrank:20,meta:{twoPopulationRole:'combined'},
      line:{...style.combinedLine,color:colors.combined},
      hoverlabel:{bgcolor:'#fff',bordercolor:colors.combined,font:{color:colors.combined}},
      hovertemplate:'Length: %{x:.0f} bp<br>Fitted value: %{y:.2f}<extra>Combined model</extra>'});
    const layout=JSON.parse(JSON.stringify(base.layout));
    layout.showlegend=true;layout.barmode='overlay';layout.bargap=0;
    layout.paper_bgcolor=colors.background;layout.plot_bgcolor=colors.background;
    layout.xaxis={...layout.xaxis,title:{text:'Telomere length (bp)'}};
    layout.yaxis={...layout.yaxis,title:{text:'Read count'},autorange:true,rangemode:'tozero',gridcolor:colors.grid};delete layout.yaxis.range;
    // Retain fitted values as presentation metadata for the shared export UI.
    layout.meta={...layout.meta,twoPopulationSummary:model.components.map((c,k)=>({median:c.mean,weight:c.weight,color:componentColor(k)}))};
    // Direct labels stay over their fitted medians; only text shifts to avoid collisions.
    layout.annotations=[...(layout.annotations||[]),...model.components.map((c,k)=>({
      name:'population-median-value',showarrow:false,
      font:{size:13,color:componentColor(k)},bgcolor:'#FFFFFF'
    }))];
    style.positionMedians(layout,plot?.clientWidth||layout.width||760);
    style.positionCutoff(layout);
    const medianShapeOffset=(layout.shapes||[]).length;
    const medianHeights=model.components.map(c=>model.n*width*c.weight/(c.sd*Math.sqrt(2*Math.PI)));
    layout.shapes=[...(layout.shapes||[]),...model.components.map((c,k)=>({
      name:'population-median-'+k,type:'line',xref:'x',yref:'y',
      x0:c.mean,x1:c.mean,y0:0,y1:medianHeights[k],layer:'above',opacity:.65,
      line:{...style.medianLine,color:componentColor(k),dash:style.medianDashes[k]}
    }))];
    layout.legend={...layout.legend,traceorder:'normal',itemsizing:'constant'};
    const markerUnits=scale=>Object.fromEntries(medianHeights.map((height,k)=>['shapes['+(medianShapeOffset+k)+'].y1',height*scale]));
    const ys=data.map(t=>t.y.slice());
    layout.updatemenus=[{visible:false,buttons:[
      {label:'Read count',args:[{y:ys},{'yaxis.title.text':'Read count','yaxis.tickformat':',d','yaxis.ticksuffix':'',...markerUnits(1)}]},
      {label:'Percentage',args:[{y:ys.map(y=>y.map(v=>v*100/model.n))},{'yaxis.title.text':'Percentage (%)','yaxis.tickformat':'.1f','yaxis.ticksuffix':'%',...markerUnits(100/model.n)}]}
    ]}];
    const note='Two-normal mixture fitted to '+model.n.toLocaleString()+' measured positive lengths.';
    return {data,layout,config:base.config,note,summary:model};
  }

  function renderSummary(section, model) {
    let panel=section.querySelector('.two-population-summary');
    if (!model) {if(panel)panel.hidden=true;return;}
    if (!panel) {
      panel=document.createElement('div');panel.className='two-population-summary';
      section.appendChild(panel);
    }
    panel.hidden=false;panel.replaceChildren();
    const details=document.createElement('details'), title=document.createElement('summary'), explanation=document.createElement('p');
    title.textContent='About the fit';
    explanation.textContent='Two fitted components do not establish two biological populations or guarantee two peaks. Direct labels and distinct dashed median markers identify the fitted distributions. Fills provide context, not individual read assignments. Use the legend to isolate overlapping components or show the combined model. Each median is estimated from its fitted normal component, whose median equals its mean; it is not calculated from a hard assignment of reads. Curves show expected counts or percentages per histogram-bin width. Normal components are displayed only at nonnegative lengths.';
    details.appendChild(title);details.appendChild(explanation);panel.appendChild(details);
  }
  window.reportTwoPopulation={figure,cancel,renderSummary,prepareHistogram,colors};
})();
