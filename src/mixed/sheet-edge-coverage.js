// A float32 projection of the continuous edge can move the boundary of a
// sheet by a few ulps. On its adjoining regions prepare both drawings and
// retain the packet's material-side coverage equation for the narrow border.
import {filmBounds,segmentLookup} from './film-segments.js';
import {along,dot,minus,plus,times,unit,nearestSurface} from './region-geometry.js';

export function sheetEdgeCoverage(shapes,basis,store,work){
  const edges=[],rr=dot(basis.r,basis.r),vv=dot(basis.v,basis.v);
  const project=p=>{const v=minus(p,basis.p),z=dot(v,basis.d);return [dot(v,basis.r)/rr/z,dot(v,basis.v)/vv/z];};
  for(const s of shapes){
    if(s.r || s.emissive)continue;
    const h=dot(s.n,minus(s.c,basis.p));if(Math.abs(h)<1e-6)continue;
    for(let i=0;i<s.v.length;i++){
      let p=s.v[i],q=s.v[(i+1)%s.v.length];
      const a=dot(minus(p,basis.p),basis.d),b=dot(minus(q,basis.p),basis.d);
      if(Math.max(a,b)<1e-5)continue;
      if(a<1e-5)p=along(p,minus(q,p),(1e-5-a)/(b-a));
      if(b<1e-5)q=along(q,minus(p,q),(1e-5-b)/(a-b));
      const u=project(p),v=project(q),side=s.sides[i],n=along(side,s.n,(dot(side,minus(basis.p,s.v[i]))+2e-7)/h);
      const x=dot(n,basis.r),y=dot(n,basis.v),d=Math.hypot(x,y);
      if(d<1e-9)continue;
      const line=[x/d,y/d,dot(n,basis.d)/d],pad=2e-6*(1+Math.abs(line[2]));
      const box=filmBounds([u,v]).map(([a,b])=>[a-pad,b+pad]);
      edges.push({s,i,line,pad,box});
    }
  }
  const lookup=segmentLookup(edges);
  return (r,base,trace)=>{
    const box=filmBounds(r.poly),owner=store.read(base,1),selectors=[];
    const center=times(r.poly.reduce(plus,[0,0]),1/r.poly.length);
    const direction=plus(along(basis.d,basis.r,center[0]),times(basis.v,center[1]));
    for(const e of lookup(box)){
      const [x,y,c]=e.line,ds=r.poly.map(v=>v[0]*x+v[1]*y+c);
      if(Math.min(...ds)>e.pad || Math.max(...ds)<-e.pad)continue;
      const near=[];
      for(let i=0;i<r.poly.length;i++){
        const p=r.poly[i],j=(i+1)%r.poly.length,q=r.poly[j];
        if(Math.abs(ds[i])<=e.pad)near.push(p);
        if(ds[i]*ds[j]<0)near.push(along(p,minus(q,p),ds[i]/(ds[i]-ds[j])));
      }
      if(!near.length)continue;
      const m=times(near.reduce(plus,[0,0]),1/near.length),height=m[0]*x+m[1]*y+c;
      if(m.some((v,k)=>v<e.box[k][0] || v>e.box[k][1]))continue;
      const uv=[-1,1].map(k=>along(m,[x,y],k*4*e.pad-height));
      const ids=uv.map(q=>{
        const d=unit(plus(along(basis.d,basis.r,q[0]),times(basis.v,q[1])));
        return nearestSurface(shapes,basis.p,d,-1,work).id;
      });
      if(ids[1]!==e.s.i || ids[0]===ids[1] || !ids.includes(owner))continue;
      const drawings=ids.map((id,i)=>id===owner?base:trace(uv[i]));
      const depth=Math.fround(dot(e.s.n,minus(e.s.c,basis.p))/dot(e.s.n,direction));
      selectors.push({depth,sheet:e.s.i,edge:[e.s.i,e.i,...drawings],line:[...e.line,e.pad]});
    }
    if(!selectors.length)return base;
    // Coplanar adjoining sheets can both own the tolerance strip. The
    // packet then gives precedence to their authored order. Establish the
    // stack here so rasterization needs only its named coverage equations.
    selectors.sort((a,b)=>a.depth-b.depth || a.sheet-b.sheet);
    work.preparedSheetBorders=(work.preparedSheetBorders??0)+selectors.length;
    return store.intern([[-1,owner,base,selectors.length],...selectors.flatMap(s=>[s.edge,s.line])]);
  };
}
