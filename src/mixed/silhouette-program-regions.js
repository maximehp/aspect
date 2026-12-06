import {orderedContourSections} from './ordered-contour-sections.js';
import {visitDualSectors} from './dual-contour-corners.js';
// Each exposed silhouette has its own receiver-space selector. A short,
// nearly end-on hull edge can rotate in packet precision even across a
// small material region. In the dual plane its boundary crosses a finite
// set of named corners. Prepare the possible contours on both sides here.
import {along,minus,plus,times} from './region-geometry.js';
import {interpolantProgram} from './aperture-arithmetic.js';
import {packedHeight} from './packed-aperture-math.js';
import {preparedContourMoments} from './prepared-contour-moments.js';

export function silhouetteProgramRegions(store,piece,world,first,sample,light,work){
  const read=store.read,cache=new Map(),owners=new Set();
  function decode(program){
    const terms=read(program+1,0);if(terms<0 || read(terms,1)!==-6)return;
    const runs=new Map();
    for(let i=0;i<read(terms,0);i++){
      const row=read(terms+1+(i>>2),i%4);
      const id=read(row,2);runs.set(id,read(row,0));owners.add(id);
    }
    return runs;
  }
  const center=times(piece.reduce(plus,[0,0]),1/piece.length),mid=world(center),base=decode(first);
  if(!base)return first;
  const blank=store.references([],-2,0);
  function site(p){
    const key=p.join('/');let row=cache.get(key);
    if(!row){
      const events=new Map(),supports=new Map(),lines=new Map();
      const contours=new Map(),conditioning={supports,lines,contours},program=sample(p,{machineEvents:events,conditioning});
      row={p,runs:decode(program),events,supports,contours,variant:conditioning.variant,
        measure:preparedContourMoments(read,p,light,lines,work)};cache.set(key,row);
    }
    return row;
  }
  const corners=piece.map(v=>world(along(v,minus(center,v),.015)));
  const points=[site(mid),...corners.map(site)];
  for(let i=0;i<corners.length;i++){
    points.push(site(times(plus(corners[i],corners[(i+1)%corners.length]),.5)));
    points.push(site(times(plus(corners[i],mid),.5)));
  }
  const leaf=at=>store.intern([[0,0,-1,0],[at,-1,0,0]]);
  function decision(rows,keys){
    if(rows.every(r=>r.run===rows[0].run))return leaf(rows[0].run);
    let best,score=0;
    for(const [key,event] of keys){
      const parts=[[],[]];let available=true;
      for(const row of rows){
        const e=row.events.get(key);if(!e){available=false;break;}
        parts[e.sign].push(row);
      }
      if(!available || !parts[0].length || !parts[1].length)continue;
      const balance=Math.min(...parts.map(items=>items.length));
      const labels=parts.map(items=>new Set(items.map(s=>s.run)));
      const shared=[...labels[0]].filter(v=>labels[1].has(v)).length;
      const gain=balance/(1+shared);
      if(gain>score){best={parts,event};score=gain;}
    }
    if(!best){
      work.unresolvedSilhouetteRuns=(work.unresolvedSilhouetteRuns??0)+1;
      return leaf(rows[0].run);
    }
    const [a,b]=best.parts.map(part=>decision(part,keys));if(a===b)return a;
    const {vertex,edge,axis}=best.event,at=interpolantProgram(store,vertex,work,edge);
    if(at===null)return leaf(rows[0].run);
    work.preparedInterpolantRegions=(work.preparedInterpolantRegions??0)+1;
    return store.intern([[a,b,6,0],[at,axis,light.lamp.i,0]]);
  }
  function dualRegion(owner,seed,support){
    const {axis,coeff,uncertainty}=support,omitted={alternate:{owner,axis,omit:true}};
    const omittedEdge=seed.variant?.(owner,omitted.alternate),poly=omittedEdge?.vertices;
    if(!poly || poly.length<3)return;
    const corners=omittedEdge.corners,heights=corners.map(v=>packedHeight(coeff,v.uv));
    const fixed=corners.map(({uv},i)=>Math.abs(heights[i])>uncertainty[2]+
      Math.abs(uv[0])*uncertainty[0]+Math.abs(uv[1])*uncertainty[1]?Number(heights[i]>=0):-1);
    if(fixed.every(v=>v>=0))return;
    const rows=[],seen=new Set(),keyMap=new Map();
    const predicates=corners.map(vertex=>({vertex,axis}));
    function record(line,run){
      const signs=corners.map(v=>Number(packedHeight(line,v.uv)>=0));
      const key=signs.join('');if(signs.some((s,i)=>fixed[i]>=0 && fixed[i]!==s))return;
      let events=seed.events;
      if(run===undefined){
        const delta=line.map((v,k)=>v-coeff[k]);
        const variant=seed.variant(owner,{owner,axis,delta});
        if(!variant)return;
        run=variant.run<0?blank:variant.run;events=variant.events;
      }
      const codes=new Map(signs.map((sign,i)=>['dual/'+i,{...predicates[i],sign}]));
      for(const [name,e] of events??[])if(e.owner===owner)codes.set(name,e);
      const route=key+'/'+run+'/'+[...codes.values()].map(e=>e.sign).join('');
      if(seen.has(route))return;seen.add(route);
      for(const [name,e] of codes)keyMap.set(name,e);
      rows.push({run,events:codes});
    }
    record(coeff,seed.runs.get(owner)??blank);
    const magnitude=Math.max(...coeff.map(Math.abs),1e-20);
    record([0,0,magnitude]);record([0,0,-magnitude]);
    // A line cuts a convex polygon on two edges. The signs at its
    // vertices name the complete contour, including each selected end.
    const sides=poly.map((v,i)=>times(plus(v.uv,poly[(i+1)%poly.length].uv),.5));
    for(let i=0;i<sides.length;i++)for(let j=0;j<i;j++){
      const [x,y]=sides[i],[u,v]=sides[j],h=Math.hypot(y-v,u-x);if(h<1e-12)continue;
      const line=times([y-v,u-x,x*v-y*u],magnitude/h);
      record(line);record(times(line,-1));
    }
    if(corners.length>poly.length){
      visitDualSectors(corners,fixed,magnitude,record);
      work.dualOverlapCorners=(work.dualOverlapCorners??0)+corners.length-poly.length;
    }
    if(rows.length<2 || rows.every(r=>r.run===rows[0].run))return;
    work.conditionedSilhouetteVariants=(work.conditionedSilhouetteVariants??0)+rows.length;
    return decision(rows,keyMap);
  }
  const blocks=[];let edges=0,changed=false;
  for(const owner of [...owners].sort((a,b)=>a-b)){
    const run=base.get(owner)??blank,rows=points.filter(row=>row.runs);
    if(!rows.length)continue;
    let dual;
    const seeds=rows.filter(row=>row.supports.has(owner)).sort((a,b)=>
      b.supports.get(owner).angular-a.supports.get(owner).angular);
    if(seeds.length)dual=dualRegion(owner,seeds[0],seeds[0].supports.get(owner));
    const choices=rows.map(row=>({run:row.runs.get(owner)??blank,events:row.events}));
    const keys=new Map([...choices[0].events].filter(([,e])=>e.owner===owner || e.owner===-1));
    const normal=decision(choices,keys);
    let root=normal;
    // Compare complete projected contour moments on each physical sector.
    // Some witnesses use different instruction sequences for the same
    // exposed arc. A shared law can then serve all of those witnesses.
    const laws=[...new Set([dual,normal,...choices.map(r=>leaf(r.run))].filter(v=>v!==undefined))];
    if(laws.length>1){
      const errors=rows.map((row,i)=>{
        const actual=row.measure(leaf(choices[i].run));
        return laws.map(law=>{
          const predicted=row.measure(law);
          if(!predicted || !actual)return Infinity;
          return Math.max(...predicted.map((v,k)=>Math.abs(v-actual[k])));
        });
      });
      // Numeric support witnesses are for selecting coefficients during
      // preparation. Every runtime branch uses a named aperture incidence.
      const all=rows.map((_,i)=>i);
      function best(ids){
        let law=normal,error=Infinity;
        for(let j=0;j<laws.length;j++){
          const loss=Math.max(...ids.map(i=>errors[i][j]));
          if(loss<error){law=laws[j];error=loss;}
        }
        return {law,error};
      }
      function fit(ids){
        const base=best(ids);
        if(base.error<2**-25 || !Number.isFinite(base.error))return base.law;
        let split,loss=base.error;
        for(const [key,event] of keys){
          const parts=[[],[]];
          for(const i of ids){const e=rows[i].events.get(key);if(!e)break;parts[e.sign].push(i);}
          if(!parts.every(p=>p.length) || parts[0].length+parts[1].length!==ids.length)continue;
          const error=Math.max(...parts.map(p=>best(p).error));
          if(error<loss){loss=error;split={parts,event};}
        }
        if(!split)return base.law;
        const [a,b]=split.parts.map(fit);if(a===b)return a;
        const {vertex,axis,edge}=split.event,code=interpolantProgram(store,vertex,work,edge);
        return code===null?base.law:store.intern([[a,b,6,0],[code,axis,light.lamp.i,0]]);
      }
      root=fit(all);
    }
    const alternatives=choices.some(r=>r.run!==choices[0].run)?orderedContourSections(store,rows,owner,blank,keys,decision,work):undefined;
    if(alternatives){
      // Certify the composed edge sum against independent interior rays
      // through the same receiver section before retaining its selectors.
      let whole=0,factored=0;
      const interior=piece.flatMap(v=>[.28125,.71875].map(t=>site(world(along(center,minus(v,center),t)))));
      for(const point of [...rows,...interior]){
        if(!point.runs){factored=Infinity;break;}
        const actual=point.measure(leaf(point.runs.get(owner)??blank)),full=point.measure(root);
        const parts=alternatives.map(law=>point.measure(law));
        if(!actual || !full || parts.some(m=>!m)){factored=Infinity;break;}
        whole=Math.max(whole,...full.map((x,k)=>Math.abs(x-actual[k])));
        factored=Math.max(factored,...actual.map((x,k)=>Math.abs(parts.reduce((v,m)=>v+m[k],0)-x)));
      }
      if(factored<2**-26 && whole>2**-22){
        for(const law of alternatives){
          if(read(law,2)>=0)blocks.push([law,1,owner,0]);
          else if(read(law+1,0)!==blank)blocks.push([read(law+1,0),0,owner,0]);
        }
        changed=true;edges+=alternatives.length;
        work.orderedContourSections=(work.orderedContourSections??0)+alternatives.length;
        continue;
      }
    }
    if(read(root,2)<0){
      const at=read(root+1,0);if(at!==blank){edges+=read(at,2);blocks.push([at,0,owner,0]);}
      changed||=at!==run;
    }else{
      blocks.push([root,1,owner,0]);changed=true;
      work.silhouetteRunSelectors=(work.silhouetteRunSelectors??0)+1;
    }
  }
  if(!changed)return first;
  const at=store.references(blocks,-6,edges);
  return store.intern([[0,0,-1,0],[at,read(first+1,1),read(first+1,2),read(first+1,3)]]);
}
