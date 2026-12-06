// From a point on a finite source, the set of receivers behind a convex
// blocker is convex. Intersect the blocker's inner projections at all receiver
// extremes. Every point of this common area is shadowed on the entire cell.
const sub=(a,b)=>a.map((x,k)=>x-b[k]);
const dot=(a,b)=>a.reduce((s,x,k)=>s+x*b[k],0);
function hull(points){
  const sorted=points.slice().sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  function chain(vertices){
    const out=[];
    for(const p of vertices){
      while(out.length>1){
        const a=out.at(-2),b=out.at(-1);
        if((b[0]-a[0])*(p[1]-a[1])>(b[1]-a[1])*(p[0]-a[0]))break;
        out.pop();
      }
      out.push(p);
    }
    return out.slice(0,-1);
  }
  return [...chain(sorted),...chain(sorted.reverse())];
}
function clip(poly,line){
  const out=[];
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length];
    const a=dot(line.slice(0,2),p)+line[2],b=dot(line.slice(0,2),q)+line[2];
    if(a>=0)out.push(p);
    if(a*b<0)out.push(p.map((x,k)=>x+(q[k]-x)*a/(a-b)));
  }
  return out;
}
function commonCore(shape,points,gate,lamp,axes,stats,relative=false) {
  const {u,v,w,du,dv}=axes;
  let poly=gate;
  const inside=shape.r>0?[0,1,2].flatMap(k=>[-1,1].map(sign=>shape.c.map((x,i)=>x+(k===i?sign*.75*shape.r:0)))):
    shape.vertices.map(p=>p.map((x,k)=>shape.c[k]+.97*(x-shape.c[k])));
  for(const p of points){
    const depth=lamp.c[w]-p[w],dir=Math.sign(depth);
    if(!inside.every(q=>dir*(q[w]-p[w])>.001 && dir*(lamp.c[w]-q[w])>.001))return null;
    const image=inside.map(q=>{
      const t=(relative?shape.c[w]-p[w]:depth)/(q[w]-p[w]);
      return [(p[u]+t*(q[u]-p[u])-lamp.c[u])/du,(p[v]+t*(q[v]-p[v])-lamp.c[v])/dv];
    });
    const h=hull(image);
    if(h.length<3)return null;
    if(!poly)poly=h.slice();
    for(let i=0;i<h.length;i++){
      const a=h[i],b=h[(i+1)%h.length],ds=sub(b,a),length=Math.hypot(...ds);
      if(length<1e-12)continue;
      const n=[-ds[1]/length,ds[0]/length];
      const erosion=relative?.0003/Math.min(Math.abs(du),Math.abs(dv))+2e-7:.00008;
      poly=clip(poly,[...n,-dot(n,a)-erosion]);stats.shadowInteriorClips++;
      if(poly.length<3)return null;
    }
  }
  const center=poly.reduce((s,a)=>s.map((x,k)=>x+a[k]/poly.length),[0,0]);
  const sizes=center.map((c,k)=>Math.min(c-Math.min(...poly.map(p=>p[k])),Math.max(...poly.map(p=>p[k]))-c));
  let factor=1;
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length],n=[p[1]-q[1],q[0]-p[0]];
    const r=dot(n.map(Math.abs),sizes);
    if(r>0)factor=Math.min(factor,dot(n,sub(center,p))/r);
  }
  const half=sizes.map(x=>factor*x-(relative?2e-7:.00001));
  if(half.some(x=>x<=(relative?2e-7:.00001)))return null;
  return center.map((x,k)=>[Math.fround(x-half[k]),Math.fround(x+half[k])]);
}
// Transport an inscribed rectangle in the plane w = blocker.c[w] to
// the source. A translation proportional to a transverse receiver coordinate
// tracks parallax. After multiplying by the positive projection denominator
// its membership inequalities are multi-affine (u or v is distinct from w).
// Thus checking all receiver corners certifies the entire moving rectangle.
function transportedCore(shape,points,gate,lamp,axes,stats,initial){
  const middle=commonCore(shape,points,null,lamp,axes,stats,true);
  const area=r=>r?(r[0][1]-r[0][0])*(r[1][1]-r[1][0]):0;
  let best={rect:initial,motion:[0,0,0,0]},size=area(initial);
  if(!middle)return best;
  const {u,v,w,du,dv}=axes;
  const p0=points[0].map((_,k)=>points.reduce((sum,p)=>sum+p[k]/points.length,0));
  const t0=(shape.c[w]-p0[w])/(lamp.c[w]-p0[w]);
  if(!(t0>0 && t0<1))return best;
  for(let dim=0;dim<2;dim++){
    const k=dim?v:u,delta=Math.fround((1-1/t0)/(dim?dv:du)),anchor=Math.fround(p0[k]);
    const rect=[[-Infinity,Infinity],[-Infinity,Infinity]];
    for(const p of points){
      const t=(shape.c[w]-p[w])/(lamp.c[w]-p[w]);
      const eye=[(p[u]-lamp.c[u])/du,(p[v]-lamp.c[v])/dv];
      for(let d=0;d<2;d++){
        const shift=d===dim?delta*(p[k]-anchor):0;
        const lower=(middle[d][0]-(1-t)*eye[d])/t;
        const upper=(middle[d][1]-(1-t)*eye[d])/t;
        const guard=.00002*(1+Math.abs(shift)+Math.abs(delta)*(1+Math.abs(p[k])));
        rect[d][0]=Math.max(rect[d][0],Math.max(lower,gate[0][d])-shift+guard);
        rect[d][1]=Math.min(rect[d][1],Math.min(upper,gate[2][d])-shift-guard);
      }
    }
    if(rect.some(([a,b])=>a>=b)||area(rect)<=size)continue;
    size=area(rect);best={rect,motion:[dim?0:delta,dim?delta:0,k,anchor]};
  }
  return best;
}
export function compileShadowInteriors(shapes,ids,points,input,lamp,axes,put,data,stats){
  if(shapes.length>64)return -1;
  stats.shadowInteriorClips??=0;
  const lo=input[0].map(r=>r[1]+.00012),hi=input[2].map(r=>r[0]-.00012);
  if(lo.some((x,k)=>x>=hi[k]))return -1;
  const gate=[[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]]];
  const rects=ids.map(id=>{
    const initial=commonCore(shapes[id],points,gate,lamp,axes,stats);
    return {id,...transportedCore(shapes[id],points,gate,lamp,axes,stats,initial)};
  }).filter(r=>r.rect);
  if(!rects.length)return -1;
  const address=data.length/4;
  for(let i=0;i<shapes.length;i++){put(1,1,-1,-1);put(0,0,0,0);}
  for(const {id,rect:[[x0,x1],[y0,y1]],motion} of rects){
    const i=4*(address+2*id);
    data[i]=x0;data[i+1]=y0;data[i+2]=x1;data[i+3]=y1;
    motion.forEach((v,k)=>{data[i+4+k]=v;});
    if(motion[0]||motion[1])stats.transportedInteriorRegions=(stats.transportedInteriorRegions??0)+1;
  }
  stats.shadowInteriorRegions=(stats.shadowInteriorRegions??0)+rects.length;
  return address;
}
export function shadowInteriorShader(source) {
  const use='if(ranges[i].x>=0){iv=packedCover';
  if(!source.includes(use))throw Error('Missing shadow union operands');
  return source.replace('var total=0;var vertices=0;', 'var interiorRoot=-1;var total=0;var vertices=0;')
    .replace('var sum=area(l,p,k,&base);',
      'if(polygonRefs>=0){interiorRoot=i32(zones[polygonRefs-2].x);}var sum=area(l,p,k,&base);')
    .replace(use,`if(interiorRoot>=0){
        let at=interiorRoot+2*refs[i].x;let motion=zones[at+1];
        let core=zones[at]+motion.xyxy*(p[i32(motion.z)]-motion.w);
        if(all(min(a,b)>core.xy) && all(max(a,b)<core.zw)){hidden=true;break;}
      }`+use);
}
