import {contourInstruction} from './contour-instructions.js';
// Compare already prepared contour laws at a material point. The signed
// area and first moments distinguish changes in exposed intervals while
// allowing equivalent interpolation schedules to share a receiver leaf.
import {packedCross,packedDifference,packedDot,packedHeight,packedMix,packedWedge} from './packed-aperture-math.js';

export function preparedContourMoments(read,p,light,lines,work){
  const f=Math.fround,q=p.map(f),values=new Map(),runs=new Map();
  const vector=at=>[read(at,0),read(at,1),read(at,2)];
  function line(at){
    if(lines.has(at))return lines.get(at);
    const kind=read(at,0);let h;
    if(kind===0)h=[read(at,1),read(at,2),read(at,3)];
    if(kind===1){
      const a=packedDifference(vector(read(at,1)),q),b=packedDifference(vector(read(at,2)),q);
      const v=packedCross(a,b);h=[packedDot(light.u,v),packedDot(light.v,v),packedDot(packedDifference(light.c,q),v)];
    }
    if(h)lines.set(at,h);return h;
  }
  function evaluate(at,test){
    const slots=[[-1,-1],[1,-1],[1,1],[-1,1]],moments=[0,0,0];let origin,axis,edge;
    for(let j=0;j<read(at,0);j++){
      const row=contourInstruction(read,at,j),op=read(row,0);
      const a=slots[read(row,1)],b=slots[read(row,2)],to=read(row,3);
      if(op===-2){
        if(test>=0){const h=line(test);return h?packedHeight(h,a):NaN;}
        const det=a[0]*b[1]-a[1]*b[0];
        moments[0]+=det;moments[1]+=det*(a[0]+b[0]);moments[2]+=det*(a[1]+b[1]);continue;
      }
      if(op===-9)return packedWedge([f(b[0]-a[0]),f(b[1]-a[1])],[f(slots[to][0]-a[0]),f(slots[to][1]-a[1])]);
      if(op===-4 || op===-6 || op===-7){
        origin=a;edge=[f(b[0]-a[0]),f(b[1]-a[1])];axis=[-edge[1],edge[0],packedWedge(edge,[-a[0],-a[1]])];
        if(op===-6)return packedHeight(axis,slots[to]);
        continue;
      }
      if(op>=0)axis=line(op);
      if(!axis)return;
      const height=v=>op===-8?packedWedge(edge,[f(v[0]-origin[0]),f(v[1]-origin[1])]):packedHeight(axis,v);
      const x=height(a),y=height(b),t=x===y?.5:Math.max(0,Math.min(1,f(x/f(x-y))));
      slots[to]=[packedMix(a[0],b[0],t),packedMix(a[1],b[1],t)];
    }
    return moments;
  }
  return function measure(root){
    let at=root;
    while(read(at,2)>=0){
      if(read(at,2)!==6)return;
      const h=evaluate(read(at+1,0),read(at+1,1));if(!Number.isFinite(h))return;
      at=read(at,Number(h>=0));
    }
    const run=read(at+1,0);
    if(runs.has(run))return runs.get(run);
    const out=[0,0,0];
    for(let j=0;j<read(run,0);j++){
      const r=read(run+1+(j>>2),j%4),code=read(r,1);if(read(r,0)!==-5)return;
      if(!values.has(code))values.set(code,evaluate(code,-1));
      const value=values.get(code);if(!value)return;
      for(let k=0;k<3;k++)out[k]+=value[k];
    }
    work.preparedContourComparisons=(work.preparedContourComparisons??0)+1;
    runs.set(run,out);return out;
  };
}
