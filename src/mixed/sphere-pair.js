// A ray from a sphere stays in the plane of its incident line and center
// through reflection, refraction and every internal return. A second sphere
// centered in that plane preserves it too. Clip primary regions against the
// meridian planes through the bounds of potential exceptions before tracing.
import {along,cross,dot,minus,times,unit} from './region-geometry.js';
import {planeHit} from './exterior-source-field.js';

const corners=(lo,hi)=>Array.from({length:8},(_,i)=>lo.map((x,k)=>i&(1<<k)?hi[k]:x));
const bounds=(points,k)=>[Math.min(...points.map(p=>p[k])),Math.max(...points.map(p=>p[k]))];
function halves(poly,line){
  const left=[],right=[];
  let positive=false,negative=false;
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length];
    const a=line[0]*p[0]+line[1]*p[1]+line[2],b=line[0]*q[0]+line[1]*q[1]+line[2];
    if(a>0)positive=true;
    if(a<0)negative=true;
    if(a>=0)left.push(p);if(a<=0)right.push(p);
    if(a*b<0){const x=along(p,minus(q,p),a/(a-b));left.push(x);right.push(x);}
  }
  if(!positive || !negative)return [poly];
  return [left,right].filter(p=>p.length>=3);
}
export function pairScene(shapes,transport,layout){
  const balls=shapes.filter(s=>transport.spheres.has(s.i));
  if(balls.length!==2 || layout.mediumCount!==2 || balls.some(s=>s.contactLinks.length || s.emissive || s.mat[3]<1.01 || s.mat[3]>2.5))return;
  if(Math.hypot(...minus(balls[0].c,balls[1].c))<=balls[0].r+balls[1].r+1e-4)return;
  const lights=shapes.filter(s=>s.emissive);
  if(lights.length!==1 || lights[0].r || lights[0].kind!==0 || !lights[0].emissionOnly)return;
  const sky=lights[0],others=shapes.filter(s=>s!==sky && !balls.includes(s));
  const source=transport.sources.get(sky.i);
  if(!source)return;
  // Geometric separation makes sky the sole luminous terminal in the clear
  // domain. Other shapes keep their ordinary renderer in their exception cone.
  if(balls.some(s=>dot(sky.n,minus(s.c,sky.c))<=s.r+1e-4))return;
  if(balls.some(s=>others.some(b=>!s.lo.some((v,k)=>v>b.hi[k]+1e-4 || s.hi[k]<b.lo[k]-1e-4))))return;
  const guard=Math.max(1e-4,...shapes.flatMap(s=>[...s.lo,...s.hi].map(x=>Math.abs(x)*8*2**-23)));
  const box=others.length?[0,1,2].map(k=>[Math.min(...others.map(s=>s.lo[k]))-guard,Math.max(...others.map(s=>s.hi[k]))+guard]):null;
  // Compose a known entry/chord/exit sequence with the one possible exterior
  // successor. The returned function also accepts a known surface entry for
  // hidden surface and onward reads, independent of a camera.
  function evaluate(origin,dir,work,entry,from){
    if(!Math.hypot(...dir) || dot(sky.n,minus(origin,sky.c))<=0 || (!entry && balls.some(s=>Math.hypot(...minus(origin,s.c))<s.r-1e-9)))return;
    const sum=[0,0,0],rays=[{p:origin,d:unit(dir),w:[1,1,1],from,entry}];
    const push=(ray)=>{if(Math.max(...ray.w)>=1e-5)rays.push(ray);};
    while(rays.length){
      const {p,d,w,from,entry}=rays.pop();
      let dist=Infinity,receiver=entry;
      if(entry===undefined){
        for(const s of balls){
          if(s.i===from)continue;
          const off=minus(p,s.c),v=cross(off,d),disc=s.r*s.r-dot(v,v);
          if(disc<=0)continue;
          const t= -dot(off,d)-Math.sqrt(disc);if(t>0 && t<dist){dist=t;receiver=s;}
        }
        let near=0,far=dist;
        if(box)for(let k=0;k<3;k++){
          if(d[k]===0){if(p[k]<box[k][0] || p[k]>box[k][1]){far=-1;break;}}
          else{
            const a=(box[k][0]-p[k])/d[k],b=(box[k][1]-p[k])/d[k];
            near=Math.max(near,Math.min(a,b));far=Math.min(far,Math.max(a,b));
          }
        }
        if(box && near<=far)return;
      }
      if(!receiver){
        if(source.intersect(p,d,work)?.side===0)for(let k=0;k<3;k++)sum[k]+=w[k]*source.rgb[k];
        continue;
      }
      const ball=receiver,law=transport.spheres.get(ball.i),q=entry?p:along(p,d,dist);
      const inc=law.incidence(q,d,work),R=inc.R;
      push({p:q,d:inc.reflected,w:times(w,R),from:ball.i});
      if(!inc.inside)continue;
      let weight=times(w,(1-R)/(law.ior**2)),point=q,chord=inc.inside;
      while(Math.max(...weight)>=1e-5){
        const out=law.exit(inc,point,chord,work);
        weight=weight.map((x,k)=>x*inc.loss[k]);
        push({p:out.point,d:out.d,w:times(weight,(1-R)*law.ior**2),from:ball.i});
        point=out.point;chord=out.internal;weight=times(weight,R);
      }
    }
    return sum;
  }
  return {balls,sky,source,box,guard,read(origin,d,work,departure=-1){
    if(departure!==-1){
      const ball=balls.find(s=>s.i===departure);
      if(!ball || Math.abs(Math.hypot(...minus(origin,ball.c))-ball.r)>1e-6 || dot(minus(origin,ball.c),d)<0)return;
    }
    return evaluate(origin,d,work,undefined,departure);
  },surface(id,point,incident,work){
    const ball=balls.find(b=>b.i===id);
    if(!ball || Math.abs(Math.hypot(...minus(point,ball.c))-ball.r)>1e-6 ||
        dot(minus(point,ball.c),incident)>=0)return;
    return evaluate(point,incident,work,ball,-1);
  }};
}

export function pairRegions(scene,basis,raster,work){
  const {balls,sky,box}=scene,{p,d,r,v}=basis;
  const guard=scene.guard+Math.max(...p.map(Math.abs))*8*2**-23;
  if(![[-1,-1],[-1,1],[1,-1],[1,1]].every(([u,h])=>{
    const direction=along(along(d,r,u),v,h),hit=planeHit(sky,p,direction);
    if(!hit || hit.side!==0)return false;
    const q=along(p,direction,hit.t),margin=guard+hit.t*Math.hypot(...direction)*8*2**-23;
    return sky.sides.every((n,i)=>dot(n,minus(q,sky.v[i]))>margin);
  }))return;
  const extra=box?corners(box.map(b=>b[0]-guard),box.map(b=>b[1]+guard)):[];
  // All primary rays reach either the emitter or one of the named spheres.
  // A group wholly outside any one camera frustum plane is invisible directly.
  if(extra.length && ![d,...[r,v].flatMap(a=>[-1,1].map(sign=>along(d,a,sign/dot(a,a))))].some(n=>extra.every(q=>dot(n,minus(q,p))< -1e-5)))return;
  const delta=minus(balls[1].c,balls[0].c);
  const coaxial=[p,p.map(Math.fround)].every(eye=>cross(delta,minus(balls[0].c,eye)).every(x=>x===0));
  const zones=[];
  for(const [i,s] of balls.entries()){
    const cone=corners(s.lo,s.hi).map(q=>minus(q,p));
    if(cone.some(q=>dot(q,d)<=1e-4))return;
    const uv=cone.map(q=>[dot(q,r)/dot(r,r)/dot(q,d),dot(q,v)/dot(v,v)/dot(q,d)]);
    const other=balls[1-i];
    const tests=[extra,...(coaxial?[]:[corners(other.lo.map(v=>v-guard),other.hi.map(v=>v+guard))])].filter(x=>x.length);
    const planes=tests.map(points=>points.map(q=>{
      const n=unit(cross(minus(s.c,p),minus(q,p)));
      return [dot(n,r),dot(n,v),dot(n,d)];
    }));
    zones.push({box:[bounds(uv,0),bounds(uv,1)].map(([a,b])=>[a-1e-6,b+1e-6]),planes});
  }
  const shared=[],fallback=[];let clips=0,inequalities=0;
  const divide=(poly,line)=>{clips++;return halves(poly,line);};
  for(const row of raster){
    let pieces=[row.poly];
    for(const z of zones)for(let k=0;k<2;k++)for(const value of z.box[k])
      pieces=pieces.flatMap(poly=>divide(poly,k?[0,1,-value]:[1,0,-value]));
    for(const poly of pieces){
      const center=poly.reduce((s,q)=>along(s,q,1/poly.length),[0,0]);
      const active=zones.filter(z=>z.box.every(([a,b],k)=>center[k]>=a && center[k]<=b));
      if(!active.length){shared.push({...row,poly,pairSky:true});continue;}
      let slices=[poly];
      for(const z of active)for(const lines of z.planes){
        // The set of meridians meeting a convex box is an angular interval
        // modulo pi. Only the two extreme corner planes bound that interval.
        const cuts=[];
        for(const line of lines){
          const norm=Math.hypot(line[0],line[1]);if(!norm)continue;
          const signs=lines.map(l=>(l[0]*line[1]-l[1]*line[0])/norm);
          if(Math.min(...signs)>=-1e-12 || Math.max(...signs)<=1e-12)cuts.push(line);
        }
        for(const line of cuts)slices=slices.flatMap(q=>divide(q,line));
      }
      for(const q of slices){
        const excluded=active.every(z=>z.planes.every(lines=>{
          // A linear form attains both extrema at polygon vertices. Zero
          // on the shared edge is covered by the expanded exception box.
          inequalities+=lines.length*q.length;
          const values=lines.flatMap(l=>q.map(p=>p[0]*l[0]+p[1]*l[1]+l[2]));
          return Math.min(...values)>=-1e-12 || Math.max(...values)<=1e-12;
        }));
        (excluded?shared:fallback).push({...row,poly:q});
      }
    }
  }
  work.pairMeridianInequalities=inequalities;work.pairPolygonClips=clips;
  work.pairSharedCells=shared.length;work.pairExceptionCells=fallback.length;
  return {shared,fallback,coaxial};
}

// The packed operand is in world coordinates. The GPU prepares one smooth
// material function per distinct (radius, index, absorption) tuple. Geometry
// edits can move either center without changing that tuple.
export const materialIntervals=256;
function pupil(s,{p,d,r,v}){
  const c=minus(s.c,p),rr=s.r*s.r;
  const form=(a,b)=>dot(cross(c,a),cross(c,b))-rr*dot(a,b);
  const a=form(r,r),b=form(r,v),e=form(v,v),l=form(r,d),m=form(v,d),det=a*e-b*b;
  const u=(b*m-e*l)/det,w=(b*l-a*m)/det;
  const h= -(form(d,d)+l*u+m*w);
  const ru=Math.sqrt(h*e/det),half=Math.sqrt(h/e),slope= -b/e;
  return [[u,w,ru,Math.hypot(half,slope*ru)],[slope,half,0,0]];
}
export function packPair(scene,transport,store,enabled,basis){
  const {balls,sky,box}=scene;
  const header=store.put(balls[0].i,balls[1].i,sky.i,Number(enabled));
  store.put(...(box?.map(b=>b[0])??[0,0,0]),Number(Boolean(box)));
  store.put(...(box?.map(b=>b[1])??[0,0,0]),0);
  const addresses=store.put(0,0,0,0),jobs=[],tables=new Map();
  for(const s of balls)for(const row of enabled?pupil(s,basis):[[0,0,0,0],[0,0,0,0]])store.put(...row);
  const sequenceDirectory=store.put(0,0,0,0),sequences=[];
  if(enabled)for(const [i,s] of balls.entries()){
    const other=balls[1-i],delta=minus(other.c,s.c),fromEye=minus(s.c,basis.p);
    const distance=Math.hypot(...delta),eyeDistance=Math.hypot(...fromEye);
    const axis=times(delta,1/distance);
    const signed=eyeDistance>2*s.r && [basis.p,basis.p.map(Math.fround)].every(p=>cross(delta,minus(s.c,p)).every(x=>x===0))
      ?Math.sign(dot(delta,fromEye))*distance:0;
    const at=store.put(distance,s.r,other.r,s.mat[3]);
    store.put(...axis,eyeDistance);store.put(signed,0,0,0);
    for(let j=0;j<materialIntervals;j++)store.put(0,0,0,0);
    store.data[4*sequenceDirectory+i]=at;sequences.push(at);
  }
  for(const [i,s] of balls.entries()){
    const law=transport.spheres.get(s.i),key=[s.r,law.ior,...law.sigma].join(',');
    let at=tables.get(key);
    if(at===undefined){
      at=store.put(s.r,law.ior,0,0);store.put(...law.sigma,0);
      store.put(0,0,0,0);
      for(let j=0;j<3*(materialIntervals+1);j++)store.put(0,0,0,0);
      tables.set(key,at);jobs.push(at);
    }
    store.data[4*addresses+i]=at;
  }
  store.data[3]=header;
  return {header,jobs,sequences};
}
