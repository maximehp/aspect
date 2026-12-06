// A sheet explicitly authored as an absorbing cover owns coincident material
// on both sides. Remove that area from the covered sheet before settlement.
// Edge coordinates stay rational through the cut, including the shared seam.
import {exact,absQ,addQ,subQ,mulQ,roundedNumber} from './authored-scalar.js';
import {sheetChart,withSheetEdges} from './sheet-geometry.js';
const cmp=(a,b)=>{const d=a.n*b.d-b.n*a.d;return d<0n?-1:d>0n?1:0;};
const min=(a,b)=>cmp(a,b)<0?a:b, max=(a,b)=>cmp(a,b)>0?a:b;
const half=exact(.5);

function chart(s){
  const c=sheetChart(s),axes=[c.axisU,c.axisV],dims=axes.map(a=>a.findIndex(q=>q.n));
  if(dims.includes(-1)||dims[0]===dims[1]||axes.some((a,i)=>a.some((v,k)=>k!==dims[i]&&v.n)))return;
  return {c,axes,dims,normal:3-dims[0]-dims[1],bounds:dims.map((k,i)=>{
    const e=absQ(axes[i][k]);return [subQ(c.center[k],e),addQ(c.center[k],e)];
  })};
}

export function partitionAbsorbingCover(sheets){
  const covers=sheets.filter(s=>s.absorbingCover && !s.emission && s.color.every(v=>v===0));
  if(covers.length!==1)return;
  const cover=covers[0],mask=chart(cover);
  if(!mask)return;
  const pieces=[cover],regions=sheets.map(()=>[]),coverId=sheets.indexOf(cover);
  regions[coverId].push({index:0});
  let clipped=false;
  for(const [i,s] of sheets.entries()){
    if(i===coverId)continue;
    const f=chart(s);
    let overlap;
    if(f && f.normal===mask.normal && cmp(f.c.center[f.normal],mask.c.center[f.normal])===0){
      overlap=f.bounds.map(([a,b],k)=>{
        const [lo,hi]=mask.bounds[mask.dims.indexOf(f.dims[k])];
        return [max(a,lo),min(b,hi)];
      });
    }
    if(!overlap || overlap.some(([a,b])=>cmp(a,b)>=0)){
      regions[i].push({index:pieces.length});pieces.push(s);continue;
    }
    clipped=true;
    regions[i].push({index:0,dims:f.dims,bounds:overlap});
    const [[x0,x1],[y0,y1]]=f.bounds,[[l,r],[d,u]]=overlap;
    for(const bounds of [[[x0,l],[y0,y1]],[[r,x1],[y0,y1]],[[l,r],[y0,d]],[[l,r],[u,y1]]]){
      if(bounds.some(([a,b])=>cmp(a,b)>=0))continue;
      const center=f.c.center.map(roundedNumber),axes=f.axes.map(a=>a.map(roundedNumber));
      const edges=bounds.map(([a,b],j)=>{
        const k=f.dims[j],pair=f.axes[j][k].n>0n?[a,b]:[b,a];
        center[k]=roundedNumber(mulQ(half,addQ(a,b)));
        axes[j][k]=roundedNumber(mulQ(half,subQ(pair[1],pair[0])));
        return pair;
      });
      regions[i].push({index:pieces.length,dims:f.dims,bounds});
      pieces.push(withSheetEdges({...s,center,axisU:axes[0],axisV:axes[1]},edges));
    }
  }
  if(clipped)return {pieces,regions};
}

export function coveredSurface(regions,owner,p){
  const region=regions[owner].find(r=>!r.dims || r.dims.every((d,i)=>{
    const v=exact(p[d]),[lo,hi]=r.bounds[i];return cmp(v,lo)>=0 && cmp(v,hi)<=0;
  }));
  if(!region)throw RangeError('Point is outside the authored surface');
  return region.index;
}
