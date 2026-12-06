// In the virtual eye of a planar dielectric's first reflection, an opaque
// sheet still has straight edges. Clip each finite sheet to the reflecting
// side before projecting. These are the receiver boundaries of the reflected
// branch even where the transmitted branch selects another face entirely.
import {along,dot,minus,plus,reflect} from './region-geometry.js';
import {filmBounds,segmentLookup} from './film-segments.js';

function clip(poly,height){
  const result=[];
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],x=height(a),y=height(b);
    if(x>=0)result.push(a);
    if(x*y<0)result.push(along(a,minus(b,a),x/(x-y)));
  }
  return result;
}
export function reflectedSheetRegions(entry,shapes,basis,work){
  work.glassPathReconstructions++;
  const sign=Math.sign(dot(entry.n,minus(basis.p,entry.c)));
  const eye=plus(entry.c,reflect(minus(basis.p,entry.c),entry.n));
  const d=reflect(basis.d,entry.n),r=reflect(basis.r,entry.n),v=reflect(basis.v,entry.n);
  const rr=dot(r,r),vv=dot(v,v),segments=[],seen=new Set();
  for(const s of shapes){
    if(s===entry || s.r)continue;
    const h=p=>sign*dot(entry.n,minus(p,entry.c));
    if(s.v.every(q=>h(q)<=1e-9))continue;
    const poly=clip(clip(s.v,h),p=>dot(d,minus(p,eye))-1e-6);
    const uv=poly.map(p=>{const q=minus(p,eye),z=dot(q,d);return [dot(q,r)/rr/z,dot(q,v)/vv/z];});
    for(let i=0;i<uv.length;i++){
      const a=uv[i],b=uv[(i+1)%uv.length],x=a[1]-b[1],y=b[0]-a[0],len=Math.hypot(x,y);
      if(len<1e-12)continue;
      const box=filmBounds([a,b]);if(box.some(([lo,hi])=>lo>1 || hi< -1))continue;
      const key=[a.join('/'),b.join('/')].sort().join(':');if(seen.has(key))continue;
      seen.add(key);segments.push({a,b,box,line:[x/len,y/len,(a[0]*b[1]-a[1]*b[0])/len]});
    }
  }
  const lookup=segmentLookup(segments);
  work.reflectedSheetEdges=(work.reflectedSheetEdges??0)+segments.length;
  return poly=>{
    let cells=[poly];
    for(const edge of lookup(filmBounds(poly))){
      const next=[],line=p=>edge.line[0]*p[0]+edge.line[1]*p[1]+edge.line[2];
      for(const cell of cells){
        const h=cell.map(line);
        if(Math.min(...h)>=-1e-9 || Math.max(...h)<=1e-9){next.push(cell);continue;}
        // A convex film region uses counter-clockwise vertices. A finite
        // segment beyond any one side cannot change the drawing in it.
        const separate=cell.some((p,i)=>{
          const q=cell[(i+1)%cell.length],u=q[0]-p[0],v=q[1]-p[1];
          const at=t=>u*(t[1]-p[1])-v*(t[0]-p[0]);
          return at(edge.a)<-1e-12 && at(edge.b)<-1e-12;
        });
        if(separate){next.push(cell);continue;}
        const a=clip(cell,line),b=clip(cell,p=>-line(p));
        if(a.length<3 || b.length<3){next.push(cell);continue;}
        next.push(a,b);work.reflectedSheetSplits=(work.reflectedSheetSplits??0)+1;
      }
      cells=next;
    }
    return cells;
  };
}
