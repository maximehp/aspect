import {planarSourceField} from './material-source-cones.js';
// The boundary of a point-source shadow on a planar receiver is the
// projection of the visible blocker contour. A finite polygonal source
// changes incidence when one of its corners crosses that contour. Project
// the resulting segments into each (possibly unfolded) camera chart.
import {shadowOverlapEvents} from './shadow-overlap-events.js';
import {materialCurveOverlay} from './continuation-material.js';
import {materialRegionOverlay} from './projected-material-regions.js';
import {plus,minus,times,dot,cross,along,unit,reflect,nearestSurface} from './region-geometry.js';
const orient=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
const centroid=poly=>times(poly.reduce(plus,[0,0]),1/poly.length);
export function projectedHull(pts){
  const sorted=pts.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  function chain(list){const result=[];for(const p of list){
    while(result.length>1 && orient(result.at(-2),result.at(-1),p)<=1e-12)result.pop();result.push(p);
  }return result.slice(0,-1);}
  return [...chain(sorted),...chain(sorted.reverse())];
}
function at(l,p){return l[0]*p[0]+l[1]*p[1]+l[2];}
function split(poly,l){
  const neg=[],pos=[];
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],x=at(l,a),y=at(l,b);
    if(x>=0)pos.push(a);if(x<=0)neg.push(a);
    if(x*y<0){const p=along(a,minus(b,a),x/(x-y));neg.push(p);pos.push(p);}
  }return [neg,pos];
}
export function receiverShadowEvents(shapes,paths,work,fieldCache){
  const world=fieldCache.shadowEvents??=new Map();
  function events(s){
    if(world.has(s.i))return world.get(s.i);const result=[];
    const k=s.n.map(Math.abs).indexOf(Math.max(...s.n.map(Math.abs))),u=(k+1)%3,v=(k+2)%3;
    const sources=new Set();
    for(const path of paths){
      if(path.mirror || sources.has(path.lamp))continue;
      sources.add(path.lamp);
      const gate=paths.find(l=>l.lamp===path.lamp && l.gate)?.gate;
      const large=(Math.hypot(...path.u)+Math.hypot(...path.v))>.15*Math.hypot(...minus(s.c,path.c));
      const source=large && gate?gate:path.lamp;
      const chart=paths.find(l=>l.lamp===path.lamp && l.gate && !l.mirror);
      const inField=planarSourceField(s,path) && (!chart || planarSourceField(s,chart));
      if(large && gate)for(const edge of shadowOverlapEvents(s,shapes,gate,path.lamp,work))result.push([...edge,Boolean(inField)]);
      work.lightingBlockerSearches++;
      for(const blocker of shapes){
        work.lightingBlockerCandidates++;
        if(blocker===source||blocker===s||blocker===path.lamp||blocker.emissive)continue;
        // The same gate corner bounds two pencils. Outside the window a
        // blocker projects back towards the receiver. Inside, its shadow
        // continues forward past the object onto the receiving surface.
        for(const corner of source.v){
          const height=dot(s.n,minus(s.c,corner));if(Math.abs(height)<1e-6)continue;
          const q=[];
          let verts=blocker.vertices;
          if(blocker.r>0){
            const d=minus(blocker.c,corner),d2=dot(d,d),factor=1-blocker.r*blocker.r/d2;
            if(factor<=0)continue;
            const n=unit(d),a=unit(cross(Math.abs(n[1])<.8?[0,1,0]:[1,0,0],n)),b=cross(n,a);
            const c=along(corner,d,factor),radius=blocker.r*Math.sqrt(factor);
            verts=Array.from({length:64},(_,k)=>plus(along(c,a,radius*Math.cos(k*Math.PI/32)),times(b,radius*Math.sin(k*Math.PI/32))));
          }
          for(const b of verts){
            const d=minus(b,corner),t=height/dot(s.n,d);
            if(!Number.isFinite(t)||Math.abs(t)>2e5 || (source===path.lamp?t<.99999:t>-.00001 && t<.99999))continue;
            const p=along(corner,d,t);q.push([p[u],p[v],p]);
          }
          if(q.length<3)continue;
          const h=projectedHull(q);if(h.length<3)continue;
          const lengths=h.map((a,i)=>Math.hypot(a[0]-h[(i+1)%h.length][0],a[1]-h[(i+1)%h.length][1]));
          const reach=Math.max(...lengths);
          for(let i=0;i<h.length;i++)if(lengths[i]>Math.max(1e-5,.02*reach))
            result.push([h[i][2],h[(i+1)%h.length][2],large?.25:1,Boolean(inField)]);
        }
      }
    }
    world.set(s.i,result);return result;
  }
  return events;
}
export function shadowEventRegions(raster,shapes,paths,basis,work,zones,fieldCache={},fieldDrawings=false){
  work.materialRegionSplits=0;const material=materialRegionOverlay(zones,paths,work,fieldDrawings?(s,l)=>!planarSourceField(s,l):null);
  const views=new Map(),out=[];let serial=0;
  const mirrors=new Map();
  function mirrorView(s){
    if(!mirrors.has(s.i))mirrors.set(s.i,{p:plus(s.c,reflect(minus(basis.p,s.c),s.n)),
      d:reflect(basis.d,s.n),r:reflect(basis.r,s.n),v:reflect(basis.v,s.n)});
    return mirrors.get(s.i);
  }
  const events=receiverShadowEvents(shapes,paths,work,fieldCache);
  function projected(s,view){
    if(!views.has(view))views.set(view,new Map());
    const cache=views.get(view);if(cache.has(s.i))return cache.get(s.i);
    const lines=[],seen=new Set();
    const film=p=>{const d=minus(p,view.p),z=dot(d,view.d);return [dot(d,view.r)/dot(view.r,view.r)/z,dot(d,view.v)/dot(view.v,view.v)/z];};
    for(let [a,b,weight,inField] of events(s)){
      if(fieldDrawings && inField)continue;
      const z=dot(minus(a,view.p),view.d),w=dot(minus(b,view.p),view.d);
      if(Math.max(z,w)<.001)continue;
      if(z<.001)a=along(a,minus(b,a),(.001-z)/(w-z));
      if(w<.001)b=along(b,minus(a,b),(.001-w)/(z-w));
      const A=film(a),B=film(b),lo=A.map((v,k)=>Math.min(v,B[k])),hi=A.map((v,k)=>Math.max(v,B[k]));
      if(lo.some(v=>v>1) || hi.some(v=>v< -1))continue;
      const l=[A[1]-B[1],B[0]-A[0],A[0]*B[1]-A[1]*B[0]],len=Math.hypot(l[0],l[1]);
      if(len<1e-8)continue;
      const line=times(l,1/len),key=[...line,...lo,...hi].map(v=>Math.round(v*1e6)).join();
      if(!seen.has(key)){seen.add(key);lines.push({line,lo,hi,a:A,b:B,weight,id:++serial});}
    }
    cache.set(s.i,lines);return lines;
  }
  function subdivide(region,poly,list,level,suffix){
    const lo=[0,1].map(k=>Math.min(...poly.map(p=>p[k]))),hi=[0,1].map(k=>Math.max(...poly.map(p=>p[k])));
    let best=-1,score=0;const next=[];
    for(const event of list){
      if(event.weight===.25 && level>=6)continue;
      if(lo.some((v,k)=>v>event.hi[k])||hi.some((v,k)=>v<event.lo[k]))continue;
      const ds=poly.map(p=>at(event.line,p)),w=Math.min(Math.max(...ds),-Math.min(...ds))*event.weight;
      if(w<1e-7)continue;
      // The supporting line alone can cross a patch far beyond the finite
      // shadow edge. Both endpoints outside one patch side exclude it.
      let crosses=true;
      for(let j=0;j<poly.length;j++){
        const a=poly[j],b=poly[(j+1)%poly.length];
        if(orient(a,b,event.a)<-1e-11 && orient(a,b,event.b)<-1e-11){crosses=false;break;}
      }
      if(!crosses)continue;
      if(w>score){best=next.length;score=w;}next.push(event);
    }
    if(best<0){out.push({...region,poly,shadowKey:suffix});return;}
    const [event]=next.splice(best,1);work.shadowRegionSplits++;
    for(const [i,p] of split(poly,event.line).entries())subdivide(region,p,next,level+1,suffix+'/'+event.id+':'+i);
  }
  for(const r of raster){
    const uv=centroid(r.poly),ray=unit(plus(along(basis.d,basis.r,uv[0]),times(basis.v,uv[1])));
    const h=nearestSurface(shapes,basis.p,ray,-1,work),s=shapes[h.id];let lines=[],patches=[r.poly];
    if(s && !s.r && [0,2].includes(s.kind)){lines=projected(s,basis);patches=material(s,basis,patches);}
    if(s && [1,4].includes(s.kind)){
      const p=along(basis.p,ray,h.t),v=mirrorView(s);
      for(const [d,b] of [[reflect(ray,s.n),v],...(s.kind===4?[[ray,basis]]:[])]){
        const hit=nearestSurface(shapes,p,d,s.i,work),t=shapes[hit.id];
        if(t && !t.r && [0,2].includes(t.kind)){lines=lines.concat(projected(t,b));patches=material(t,b,patches);}
      }
    }
    for(const patch of patches)subdivide(r,patch,lines,0,'');
  }
  const refined=materialCurveOverlay(basis,shapes,fieldDrawings?s=>events(s).filter(e=>!e[3]):events,material,work,fieldCache)(out);
  work.projectedShadowEvents=serial;return refined;
}
