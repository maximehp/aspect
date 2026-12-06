import {dot,minus,along} from './region-geometry.js';

// Project conservative bounds on shapes needing a specular continuation or
// local lighting program. A footprint missing every bound sees only complete
// material fields or empty space.
export function terminalFootprints(shapes,basis,complete,work,prepared){
  if(!complete?.size)return ()=>false;
  // A stored primary ID can be ambiguous at a rounded or coplanar seam.
  // Exclude the projection of every non-covered material. Bounding boxes
  // enclose all actual hits. Perspective extrema of a positive-depth box
  // occur at its vertices. A box crossing the eye stays unrestricted.
  const others=[],caps=[];
  for(const face of shapes){
    if(!prepared?.size || !complete.has(face.i) || face.r)continue;
    const side=Number(dot(face.n,minus(basis.p,face.c))<0);
    if(!prepared.has(2*face.i+side))continue;
    const projected=face.v.map(p=>{const q=minus(p,basis.p),z=dot(q,basis.d);
      return z<=1e-6?null:[dot(q,basis.r)/(z*dot(basis.r,basis.r)),dot(q,basis.v)/(z*dot(basis.v,basis.v)),z];});
    if(projected.includes(null))continue;
    const range=k=>[Math.min(...projected.map(p=>p[k])),Math.max(...projected.map(p=>p[k]))];
    caps.push({face,x:range(0),y:range(1),near:range(2)[0]});
  }
  caps.sort((a,b)=>a.near-b.near);
  for(const s of shapes){
    if(complete.has(s.i))continue;
    const scale=1+Math.max(...s.lo.map(Math.abs),...s.hi.map(Math.abs),...basis.p.map(Math.abs));
    const pad=1e-5*scale,xy=[[],[]],depth=[];
    for(let j=0;j<8;j++){
      const q=s.lo.map((v,k)=>(j & (1<<k)?s.hi[k]+pad:v-pad)-basis.p[k]),z=dot(q,basis.d);
      depth.push(z);
      xy[0].push(dot(q,basis.r)/(z*dot(basis.r,basis.r)));xy[1].push(dot(q,basis.v)/(z*dot(basis.v,basis.v)));
    }
    if(Math.max(...depth)<=0)continue;
    const bounds=Math.min(...depth)<=0?[-Infinity,-Infinity,Infinity,Infinity]:
      [...xy.map(v=>Math.min(...v)-1e-5),...xy.map(v=>Math.max(...v)+1e-5)];
    others.push({bounds,s,pad});
  }
  return r=>{
    const x=r.poly.map(p=>p[0]),y=r.poly.map(p=>p[1]),l=Math.min(...x),b=Math.min(...y),h=Math.max(...x),t=Math.max(...y);
    let tested=false,chord;
    function cappedBundle(face){
      const offset=dot(face.n,minus(face.c,basis.p)),points=[basis.p];
      for(const [u,v] of r.poly){
        const d=along(along(basis.d,basis.r,u),basis.v,v),den=dot(face.n,d);
        if(Math.abs(den)<1e-6 || offset/den<=1e-5)return;
        const q=along(basis.p,d,offset/den);
        if(face.sides.some((n,j)=>dot(n,minus(q,face.v[j]))<=1e-5))return;
        points.push(q);
      }
      // The projected footprint is convex on this finite sheet and every
      // ray terminates no later than its crossing. Earlier complete opaque
      // sheets can occlude it without invalidating the exclusion.
      work.cappedTerminalBundles=(work.cappedTerminalBundles??0)+1;
      return [0,1,2].map(k=>[Math.min(...points.map(p=>p[k])),Math.max(...points.map(p=>p[k]))]);
    }
    return !others.some(({bounds:v,s,pad})=>{
      work.worldShadowBoundsTests=(work.worldShadowBoundsTests??0)+1;
      if(v[0]>h || v[1]>t || v[2]<l || v[3]<b)return false;
      if(!tested){
        tested=true;
        for(const c of caps){
          work.terminalCoverageTests=(work.terminalCoverageTests??0)+1;
          if(c.x[0]>l || c.x[1]<h || c.y[0]>b || c.y[1]<t)continue;
          chord=cappedBundle(c.face);if(chord)break;
        }
      }
      return !chord?.some(([lo,hi],k)=>lo>s.hi[k]+pad || hi<s.lo[k]-pad);
    });
  };
}
