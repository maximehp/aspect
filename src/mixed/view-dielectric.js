import {storeDonorGroups} from './dust-endpoint-regions.js';
// Enclose the continuous reflected and refracted families of an authored
// dielectric over a convex film region. Bounds are in world coordinates.
// The material hit is already known on the incoming branch. Grazing and
// contact bands deliberately retain ordinary visibility when unresolved.
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const minus=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const mul=(a,b)=>{const p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [Math.min(...p),Math.max(...p)];};
const unit=x=>[x,x];
const scale=(a,b)=>mul(a,unit(b));
const sum=v=>v.reduce(add,[0,0]);
const dot=(a,b)=>sum(a.map((x,i)=>scale(x,b[i])));
const normRange=a=>a.reduce((s,[x,y])=>add(s,[x*y<=0?0:Math.min(x*x,y*y),Math.max(x*x,y*y)]),[0,0]);
const divide=(x,y)=>y[0]*y[1]<=0?[-Infinity,Infinity]:mul(x,[1/y[1],1/y[0]]);
const sqrt=([a,b])=>[Math.sqrt(Math.max(0,a)),Math.sqrt(Math.max(0,b))];
const extend=(a,t)=>[a[0]-t,a[1]+t];
const clampUnit=([a,b])=>[Math.max(-1,a),Math.min(1,b)];
const cross=(a,b)=>a.map((_,k)=>minus(scale(a[(k+1)%3],b[(k+2)%3]),scale(a[(k+2)%3],b[(k+1)%3])));
const translated=(a,b)=>a.map((x,k)=>minus(x,unit(b[k])));
const rayAt=(p,t,d)=>p.map((x,k)=>add(x,mul(t,d[k])));
function cameraDirections(view,poly) {
  const v=view.f.map((f,k)=>{
    const terms=poly.map(([x,y])=>f+x*view.r[k]+y*view.v[k]);
    return extend([Math.min(...terms),Math.max(...terms)],3e-6);
  });
  const length=sqrt(normRange(v));
  return v.map(x=>extend(clampUnit(divide(x,length)),2e-6));
}
function bend(d,n,c,eta) {
  const c2=mul(c,c);
  const cos2=minus(unit(1),scale(minus(unit(1),c2),eta*eta));
  if(cos2[1]<-0.0001)return null;
  const ct=sqrt(extend(cos2,0.00002));
  return {d:d.map((x,k)=>extend(clampUnit(add(scale(x,eta),mul(minus(scale(c,eta),ct),n[k]))),0.00003)),ct};
}
export function interfaceBundle(shape,view,eta,mode,poly) {
  const d=cameraDirections(view,poly);
  const eye=view.eye.map(unit);
  if(shape.r===0){
    const slope=dot(d,shape.n);
    if(slope[0]*slope[1]<=0)return null;
    const height=shape.n.reduce((s,n,k)=>s+n*(shape.c[k]-view.eye[k]),0);
    const t=extend(divide(unit(height),slope),0.00004*(1+Math.abs(height)));
    const p=rayAt(eye,t,d);
    const sign=slope[1]<0?1:-1,n=shape.n.map(x=>unit(sign*x));
    const c=scale(slope,-sign);
    const out=mode==='reflect'?d.map((x,k)=>add(x,mul(scale(c,2),n[k]))):bend(d,n,c,sign>0?1/eta:eta)?.d;
    return out?{p,d:out}:null;
  }
  const r=shape.r,center=shape.c,delta=center.map((x,k)=>x-view.eye[k]);
  if(r<=0 || Math.hypot(...delta)<=r+0.001)return null;
  // D x (D x (C-E)) is the offset from the centre to the closest
  // point on the ray. Use its cross-product form to avoid subtracting
  // camera-sized intervals from each other in a small sphere.
  const perpendicular=cross(d,delta);
  const impact=scale(normRange(perpendicular),1/(r*r));
  // The ordinary float sphere discriminant is the difference of two
  // squared camera distances. Cover its cancellation before taking sqrt.
  const guard=0.000012*(1+delta.reduce((s,x)=>s+x*x,0)/(r*r));
  if(impact[0]>1+guard)return null;
  const c=sqrt(extend(minus(unit(1),impact),guard));
  c[1]=Math.min(1,c[1]);
  const n=d.map((v,k)=>{
    const j=(k+1)%3,l=(k+2)%3;
    const offset=scale(minus(mul(d[j],perpendicular[l]),mul(d[l],perpendicular[j])),1/r);
    return extend(clampUnit(minus(offset,mul(c,v))),0.0004);
  });
  const p=n.map((x,k)=>add(unit(center[k]),scale(x,r)));
  if(mode==='reflect')return {p,d:d.map((x,k)=>extend(clampUnit(add(x,mul(scale(c,2),n[k]))),0.0004))};
  const inner=bend(d,n,c,1/eta);
  if(!inner)return null;
  if(mode==='enter')return {p,d:inner.d};
  const exit=rayAt(p,scale(inner.ct,2*r),inner.d);
  const normal=translated(exit,center).map(x=>extend(scale(x,-1/r),0.001));
  const out=bend(inner.d,normal,extend(inner.ct,0.001),eta);
  return out?{p:exit,d:out.d}:null;
}

// Different physical shapes often share an axial extent. Its depth interval
// depends only on that slab and the outgoing ray bundle. Intern the scene
// operand once and evaluate it at most once for each bundle that reads it.
export function prepareBundleGeometry(shapes,boxes){
  const ids=new Map(),slabs=[];
  const byShape=shapes.map(s=>boxes[s.i].map(([lo,hi],axis)=>{
    const key=[axis,lo,hi].join('/');
    if(!ids.has(key)){ids.set(key,slabs.length);slabs.push({axis,lo,hi});}
    return ids.get(key);
  }));
  // For an axis-aligned sheet, plane depth depends only on the normal
  // coordinate. Either orientation gives exactly (coordinate-origin)/slope.
  // The other two axes give four finite edge tests. Preserve general
  // oriented sheets on the interval half-plane route.
  const planeIds=new Map(),planes=[];
  const unitAxis=n=>{
    const axis=n.findIndex(x=>Math.abs(x)===1);
    return axis>=0 && n.every((x,k)=>k===axis || x===0)?axis:-1;
  };
  const rectangles=shapes.map(s=>{
    if(s.r)return null;
    const axis=unitAxis(s.n);
    if(axis<0)return null;
    const extents=new Map();
    for(const [i,n] of s.sides.entries()){
      const k=unitAxis(n);
      if(k<0 || k===axis)return null;
      const span=extents.get(k)??{axis:k};
      span[n[k]>0?'lower':'upper']=s.v[i][k];extents.set(k,span);
    }
    const edges=[...extents.values()];
    if(edges.length!==2 || edges.some(e=>e.lower===undefined || e.upper===undefined))return null;
    const coordinate=s.c[axis],key=axis+'/'+coordinate;
    if(!planeIds.has(key)){planeIds.set(key,planes.length);planes.push({axis,coordinate});}
    return {plane:planeIds.get(key),edges};
  });
  return {slabs,byShape,planes,rectangles};
}
function bundleDepths(geometry){
  const n=geometry.slabs.length,stamp=new Uint32Array(n),lower=new Float64Array(n),upper=new Float64Array(n);
  const planeStamp=new Uint32Array(geometry.planes.length),planeRanges=new Array(geometry.planes.length);
  let generation=0;
  return {
    next(){if(++generation>0xffffffff){stamp.fill(0);planeStamp.fill(0);generation=1;}},
    read(id,ray){
      if(stamp[id]===generation)return;
      stamp[id]=generation;
      const {axis,lo,hi}=geometry.slabs[id],p=ray.p[axis],d=ray.d[axis];
      const left=lo-p[1],right=hi-p[0];
      let low=-Infinity,high=Infinity;
      if(d[0]*d[1]<=0){
        if(left>0){
          if(d[1]<=0){low=Infinity;high=-Infinity;}else low=left/d[1];
        }else if(right<0){
          if(d[0]>=0){low=Infinity;high=-Infinity;}else low=right/d[0];
        }
      }else{
        const a=1/d[1],b=1/d[0];
        low=Math.min(left*a,left*b,right*a,right*b);
        high=Math.max(left*a,left*b,right*a,right*b);
      }
      lower[id]=low;upper[id]=high;
    },
    plane(id,ray){
      if(planeStamp[id]!==generation){
        planeStamp[id]=generation;
        const {axis,coordinate}=geometry.planes[id],d=ray.d[axis],p=ray.p[axis];
        planeRanges[id]=d[0]*d[1]<=0?null:divide([coordinate-p[1],coordinate-p[0]],d);
      }
      return planeRanges[id];
    },
    lower,upper
  };
}
function shapeDepth(s,ray,geometry,depths) {
  const {p,d}=ray,pad=0.0004;
  let low=0,high=Infinity;
  for(const id of geometry.byShape[s.i]){
    depths.read(id,ray);
    low=Math.max(low,depths.lower[id]);high=Math.min(high,depths.upper[id]);
    if(high<low-pad)return null;
  }
  if(s.r)return {s,low,high,full:false};
  const rectangle=geometry.rectangles[s.i];
  if(rectangle){
    const t=depths.plane(rectangle.plane,ray);
    if(!t)return {s,low,high,full:false};
    if(Number.isFinite(t[0]) && Number.isFinite(t[1])){
      low=Math.max(low,t[0]-pad);high=Math.min(high,t[1]+pad);
      if(high<low-pad)return null;
      let full=t[0]>pad;
      for(const edge of rectangle.edges){
        const k=edge.axis,dir=d[k];
        const a=low*dir[0],b=low*dir[1],c=high*dir[0],e=high*dir[1];
        const lo=p[k][0]+Math.min(a,b,c,e),hi=p[k][1]+Math.max(a,b,c,e);
        if(hi-edge.lower< -pad || edge.upper-lo< -pad)return null;
        if(lo-edge.lower<pad || edge.upper-hi<pad)full=false;
      }
      return {s,low,high,full};
    }
  }
  const den=dot(d,s.n),off=dot(translated(p,s.c),s.n),num=scale(off,-1);
  if(den[0]*den[1]<=0)return {s,low,high,full:false};
  const t=divide(num,den);
  low=Math.max(low,t[0]-pad);high=Math.min(high,t[1]+pad);
  if(high<low-pad)return null;
  const position=rayAt(p,[low,high],d);
  let full=t[0]>pad;
  for(let k=0;k<4;k++){
    const side=dot(translated(position,s.v[k]),s.sides[k]);
    if(side[1]<-pad)return null;
    if(side[0]<pad)full=false;
  }
  return {s,low,high,full};
}

// Candidate bounds shrink along this authored interface's angular patch.
// Store only a destination expression for each certified cell. The BSP never
// reads the image dimensions or supplies radiance values at sample points.
export function compileDielectricView({shapes,gate,view,eta,mode,domain,put,clip,makeLeaf,stats,levels=8,orders}) {
  const boxes=orders?.boxes??shapes.map(s=>s.c.map((_,k)=>{
    const v=s.vertices.map(p=>p[k]);return extend([Math.min(...v),Math.max(...v)],0.0004);
  }));
  const geometry=orders?.bundleGeometry??prepareBundleGeometry(shapes,boxes);
  const depths=bundleDepths(geometry);
  const eligible=shapes.filter(s=>s!==gate);
  const chord=orders?.chords.charts.get(gate.i);
  function visit(poly,candidates,depth) {
    const ray=interfaceBundle(gate,view,eta,mode,poly);
    if(!ray)return makeLeaf(-2,-1,poly);
    const inside=chord?.bundle(ray);
    if(inside?.id!==undefined){
      stats.worldChordLeaves=(stats.worldChordLeaves??0)+1;
      return makeLeaf(inside.id,-1,poly);
    }
    if(inside && candidates===eligible){
      stats.worldChordExclusions=(stats.worldChordExclusions??0)+candidates.length-inside.faces.length;
      candidates=inside.faces;
    }
    const live=[];let bound=Infinity;depths.next();
    for(const s of candidates){
      stats.bundleShapeTests++;
      const span=shapeDepth(s,ray,geometry,depths);
      if(span){live.push(span);if(span.full)bound=Math.min(bound,span.high);}
    }
    const kept=live.filter(o=>o.low<=bound+0.0004*(1+bound));
    if(!kept.length)return makeLeaf(-1,-1,poly);
    if(kept.length===1)return makeLeaf(kept[0].s.i,kept[0].full?-1:-3,poly);
    if(kept.length===2 && depth>=Math.floor(levels/2))return makeLeaf(kept[0].s.i,kept[1].s.i,poly);
    if(depth>=levels)return makeLeaf(-2,-1,poly);
    const ext=[0,1].map(k=>{const v=poly.map(p=>p[k]);return [Math.min(...v),Math.max(...v)];});
    const axis=Number(ext[1][1]-ext[1][0]>ext[0][1]-ext[0][0]);
    const line=[1-axis,axis,Math.fround(-0.5*(ext[axis][0]+ext[axis][1]))];
    const [a,b]=clip(poly,line);
    if(a.length<3||b.length<3)return makeLeaf(-2,-1,poly);
    stats.bundlePolygonClips++;
    const next=kept.map(o=>o.s);
    const left=visit(a,next,depth+1),right=visit(b,next,depth+1);
    if(left===right)return left;
    const node=put(...line,right);put(left,0,0,0);return node;
  }
  return visit(domain,eligible,0);
}

function segmentBox(p,d,box,limit) {
  let lo=0,hi=limit;
  for(let k=0;k<3;k++){
    const off=minus(box[k],p[k]);
    if(d[k][0]*d[k][1]>0){
      const t=divide(off,d[k]);
      lo=Math.max(lo,t[0]);hi=Math.min(hi,t[1]);
    }else if(off[0]>0){
      if(d[k][1]<=0)return null;
      lo=Math.max(lo,off[0]/d[k][1]);
    }else if(off[1]<0){
      if(d[k][0]>=0)return null;
      lo=Math.max(lo,off[1]/d[k][0]);
    }
    if(hi+0.0002<lo)return null;
  }
  return [lo,hi];
}
export function mediumBundleCells(bank,layout) {
  return Array.from({length:layout.mediumCount},(_,medium)=>{
    const base=bank[4*(layout.mediumBase+medium)],count=bank[4*(base+4)],tree=bank[4*(base+4)+1];
    const cells=[];
    const vec=k=>Array.from(bank.subarray(4*k,4*k+3));
    for(let i=0;i<count;i++){
      const node=tree+2*i,offset=bank[4*(node+1)+3];
      if(offset<0)continue;
      const box=vec(node).map((v,k)=>extend([v,bank[4*(node+1)+k]],0.0002));
      cells.push({node,box,origin:vec(offset),grad:[1,2,3,4].map(i=>vec(i+offset))});
    }
    return {cells,tree};
  });
}
function cellFaces(cell,ray,span) {
  const signed=translated(ray.p,cell.origin);
  const lower=[{face:-1,t:[0,0]}],upper=[];
  for(let i=0;i<4;i++){
    const v=cell.grad[i],tolerance=2e-7*Math.max(...v.map(Math.abs));
    const z=extend(add(dot(signed,v),unit(Number(i===0))),0.00002*(1+v.reduce((s,x,k)=>s+Math.abs(x)*Math.max(...signed[k].map(Math.abs)),0)));
    const g=extend(dot(ray.d,v),2e-6*(1+Math.max(...v.map(Math.abs))));
    const near=add(z,mul(g,span));
    if(near[1]<-tolerance)return null;
    if(g[0]*g[1]<=0 || Math.min(...g.map(Math.abs))<tolerance){
      // The original half-open ownership rule can reject a parallel face.
      if(near[0]>2*tolerance)continue;
      return [-2,-2];
    }
    const depth=divide(scale(z,-1),g);
    (g[0]>0?lower:upper).push({face:i,t:depth});
  }
  const a=lower.find(v=>lower.every(w=>v===w || v.t[0]>w.t[1]+0.00005));
  const b=upper.find(v=>upper.every(w=>v===w || v.t[1]<w.t[0]-0.00005));
  if(a && b && a.t[0]>b.t[1]+0.00005)return null;
  return a && b?[a.face,b.face]:[-2,-2];
}
export function compileBundleDust({cells,gate,view,eta,mode,domain,put,clip,stats}) {
  // Restrict the medium law to the known interface chord. A terminal
  // segment can be arbitrarily long, but its tetrahedra have finite bounds.
  const limit=mode==='enter'?2*gate.r+0.001:1e25;
  const heads=cells.map(()=>put(-1,0,0,0));
  const cache=new Map();
  const out=[];
  const store=(rows,tree)=>{
    const key=rows.join();
    if(cache.has(key))return cache.get(key);
    const groups=storeDonorGroups(rows,tree,put);
    const root=put(rows.length,-1,groups,-1);
    for(const row of rows)put(...row);
    cache.set(key,root);
    return root;
  };
  for(let j=0;j<cells.length;j++){
    const medium=cells[j];if(!medium.cells.length)continue;
    function branch(poly,live,depth){
      const ray=interfaceBundle(gate,view,eta,mode,poly);
      if(!ray)return -1;
      const rows=[],keep=[];
      for(const cell of live){
        stats.bundleDustTests++;
        const span=segmentBox(ray.p,ray.d,cell.box,limit);
        if(!span)continue;
        const faces=cellFaces(cell,ray,span);
        if(!faces)continue;
        rows.push([cell.node,-1,...faces]);keep.push(cell);
      }
      if(depth>=3 || keep.length<8)return store(rows,medium.tree);
      const ext=[0,1].map(k=>{const v=poly.map(p=>p[k]);return [Math.min(...v),Math.max(...v)];});
      const axis=Number(ext[1][1]-ext[1][0]>ext[0][1]-ext[0][0]);
      const line=[1-axis,axis,Math.fround(-(ext[axis][0]+ext[axis][1])/2)];
      const [a,b]=clip(poly,line);
      if(a.length<3||b.length<3)return store(rows,medium.tree);
      stats.bundleDustPolygonClips++;
      const left=branch(a,keep,depth+1),right=branch(b,keep,depth+1);
      if(left<0||right<0)return store(rows,medium.tree);
      if(left===right)return left;
      const root=put(...line,right);put(left,0,0,0);return root;
    }
    out.push([heads[j],branch(domain,medium.cells,0)]);
  }
  return {head:heads[0]??-1,roots:out};
}
