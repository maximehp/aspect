// Map a donor edge to the continuous film of a reflected, transmitted or
// refracted viewing pencil. For a flat refractor the crossing point satisfies
// a scalar monotone Snell equation between the two normal projections.
import {sphericalPointImages,significantAngles} from './spherical-source-images.js';
import {refractedDonorSection,uniqueLensEntry} from './refracted-donor-section.js';
import {meridionalDonorField} from './meridional-donor-field.js';
import {sheetLensDonors} from './sheet-lens-donors.js';
import {sphericalDonorReceiver} from './spherical-donor-receiver.js';
import {contactDonorPupil} from './contact-donor-pupil.js';
import {donorWorkspace} from './donor-expression-store.js';
import {refineSourceRegion} from './source-region-refinement.js';
import {plus,minus,times,dot,cross,along,unit,reflect,nearestSurface} from './region-geometry.js';
export function dustViewChart(eye,gate,mode,work){
  function count(name){if(work){work[name]=(work[name]??0)+1;work.glassPathReconstructions++;}}
  const view=mode===1?{p:plus(gate.c,reflect(minus(eye.p,gate.c),gate.n)),
    d:reflect(eye.d,gate.n),r:reflect(eye.r,gate.n),v:reflect(eye.v,gate.n)}:eye;
  const incident=gate?dot(gate.n,minus(view.p,gate.c)):0;
  const eta=mode===2&&gate.kind===3?(incident>0?1/gate.mat[3]:gate.mat[3]):1;
  const rr=dot(view.r,view.r),vv=dot(view.v,view.v);
  const depth=p=>dot(minus(p,view.p),view.d);
  const after=p=>-Math.sign(incident)*dot(gate.n,minus(p,gate.c));
  function project(q){
    if(eta!==1){
      count('dustRefractiveProjections');
      const n=gate.n,H=Math.abs(incident),h=Math.max(0,after(q));
      const a=along(view.p,n,-incident),b=along(q,n,-dot(n,minus(q,gate.c))),delta=minus(b,a),length=Math.hypot(...delta);
      if(h<1e-10)q=b;
      else{
        let lo=0,hi=1;
        for(let j=0;j<24;j++){const u=(lo+hi)/2,t=u*length,s=(1-u)*length;
          if(eta*t/Math.hypot(t,H)<s/Math.hypot(s,h))lo=u;else hi=u;}
        q=along(a,delta,(lo+hi)/2);
      }
    }
    const dir=minus(q,view.p),z=dot(dir,view.d);
    return [dot(dir,view.r)/rr/z,dot(dir,view.v)/vv/z];
  }
  const projected=new Map();
  function film(q){
    if(eta===1)return project(q);
    const key=q.join('/');if(!projected.has(key))projected.set(key,project(q));
    return projected.get(key);
  }
  function ray(uv){
    let d=unit(plus(along(view.d,view.r,uv[0]),times(view.v,uv[1]))),p=view.p;
    if(gate){
      count('dustInterfaceCrossings');
      p=along(p,d,-incident/dot(d,gate.n));
      if(eta!==1){
        const n=times(gate.n,Math.sign(incident)),cos=-dot(n,d),ct=1-eta*eta*(1-cos*cos);
        if(ct<0)return null;d=along(times(d,eta),n,eta*cos-Math.sqrt(ct));
      }
    }
    return {p,d};
  }
  return {view,gate,mode,depth,after,film,ray,bent:eta!==1};
}
// Between the refracting entry and a terminal face of a convex solid, all
// intermediate reflections unfold into the same refracted pencil. Each
// finite donor edge therefore has a 2D image even after internal reflection.
export function interiorDustChart(first,mirrors,target,work){
  if(!mirrors.length)return first;
  const origin=mirrors.at(-1),side=Math.sign(dot(origin.n,minus(target.c,origin.c)));
  // Compose the authored mirror isometries once. On the last leg the
  // transformed entry ray meets the known last mirror plane. Every earlier
  // intersection has already been selected by this pencil's finite domain.
  let offset=[0,0,0],axes=[[1,0,0],[0,1,0],[0,0,1]];
  for(const m of mirrors){
    axes=axes.map(a=>reflect(a,m.n));offset=plus(m.c,reflect(minus(offset,m.c),m.n));
    work.glassPathReconstructions++;
  }
  const turn=d=>[0,1,2].map(k=>axes[0][k]*d[0]+axes[1][k]*d[1]+axes[2][k]*d[2]);
  const unfold=q=>{
    const d=minus(q,offset);
    work.preparedUnfoldEvaluations=(work.preparedUnfoldEvaluations??0)+1;
    return [dot(d,axes[0]),dot(d,axes[1]),dot(d,axes[2])];
  };
  return {...first,origin,imageOfEntry:q=>plus(offset,turn(q)),after:q=>side*dot(origin.n,minus(q,origin.c)),
    film:q=>first.film(unfold(q)),depth:q=>first.depth(unfold(q)),ray:uv=>{
      const r=first.ray(uv);if(!r)return null;
      const p=plus(offset,turn(r.p)),d=turn(r.d),t=dot(origin.n,minus(origin.c,p))/dot(origin.n,d);
      work.glassPathReconstructions++;
      return Number.isFinite(t)?{p:along(p,d,t),d}:null;
    }};
}

// For an entry plane a distance H from the eye, the crossing is O+v*L,
// where O is the normal foot of the eye and v reaches the normal foot of
// the unfolded target. Snell's law bounds L on its entire finite face.
// Intersect these convex envelopes for every intermediate mirror and the
// terminal face before compiling the donor regions.
export function interiorDustDomain(poly,eye,entry,mirrors,target,work){
  const height=dot(entry.n,minus(eye.p,entry.c)),H=Math.abs(height);
  const eta=height>0?1/entry.mat[3]:entry.mat[3];
  if(eta>1 || H<1e-8)return poly;
  const O=along(eye.p,entry.n,-height),rr=dot(eye.r,eye.r),vv=dot(eye.v,eye.v);
  const area=(a,b,p)=>(b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0]);
  function chain(points){
    const result=[];
    for(const p of points){
      while(result.length>=2 && area(result.at(-2),result.at(-1),p)<=0)result.pop();
      result.push(p);
    }
    return result.slice(0,-1);
  }
  for(const [i,face] of [...mirrors,target].entries()){
    const unfolded=face.v.map(q=>{
      for(let k=i-1;k>=0;k--){
        work.glassPathReconstructions++;work.dustUnfoldings=(work.dustUnfoldings??0)+1;
        const s=mirrors[k];q=plus(s.c,reflect(minus(q,s.c),s.n));
      }
      return q;
    });
    const depths=unfolded.map(q=>dot(entry.n,minus(entry.c,q))*Math.sign(height));
    if(Math.max(...depths)<-1e-7)return [];
    const v=unfolded.map(q=>minus(along(q,entry.n,dot(entry.n,minus(entry.c,q))),O));
    const B=Math.max(...v.map(a=>Math.hypot(...a))),lo=H/(H+eta*Math.max(0,...depths));
    const hi=H/(H+eta*Math.max(0,Math.min(...depths))/Math.sqrt(1+(1-eta*eta)*(B/H)**2));
    const points=[];
    for(const t of [lo,hi])for(const d of v){
      const ray=minus(along(O,d,t),eye.p),z=dot(ray,eye.d);
      if(z<=1e-6)return poly;
      points.push([dot(ray,eye.r)/rr/z,dot(ray,eye.v)/vv/z]);
    }
    points.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    const ring=chain(points).concat(chain(points.reverse()));if(ring.length<3)continue;
    for(let j=0;j<ring.length && poly.length;j++){
      const a=ring[j],b=ring[(j+1)%ring.length],next=[],pad=1e-6*Math.hypot(...minus(b,a));
      for(let k=0;k<poly.length;k++){
        const p=poly[k],q=poly[(k+1)%poly.length],x=area(a,b,p)+pad,y=area(a,b,q)+pad;
        if(x>=0)next.push(p);if(x*y<0)next.push(along(p,minus(q,p),x/(x-y)));
      }
      poly=next;
    }
    work.interiorPencilSections=(work.interiorPencilSections??0)+1;
  }
  return poly;
}
// Trace the fixed pair of plane supports. Inverting this map for a donor
// vertex is a pose operation. The renderer later projects only the two
// already selected faces and evaluates the resulting donor expression.
export function exitDustChart(first,exit,interiorRay,reflections,work){
  const view=first.view,side=dot(exit.n,interiorRay.d)>0?1:-1,eta=side>0?exit.mat[3]:1/exit.mat[3];
  const n=times(exit.n,-side),after=p=>side*dot(exit.n,minus(p,exit.c));
  function ray(uv){
    let r=first.ray(uv);if(!r)return null;
    for(const mirror of reflections){
      work.glassPathReconstructions++;
      const t=dot(mirror.n,minus(mirror.c,r.p))/dot(mirror.n,r.d);
      if(t< -1e-8 || !Number.isFinite(t))return null;
      r={p:along(r.p,r.d,t),d:reflect(r.d,mirror.n)};
    }
    work.glassPathReconstructions++;work.dustSecondCrossings=(work.dustSecondCrossings??0)+1;
    const t=dot(exit.n,minus(exit.c,r.p))/dot(exit.n,r.d),cos=-dot(n,r.d),ct=1-eta*eta*(1-cos*cos);
    if(ct<0 || t< -1e-8 || !Number.isFinite(t))return null;
    return {p:along(r.p,r.d,t),d:along(times(r.d,eta),n,eta*cos-Math.sqrt(ct))};
  }
  const k=exit.n.map(Math.abs).indexOf(Math.max(...exit.n.map(Math.abs))),u=(k+1)%3,v=(k+2)%3,cache=new Map();
  // This exit chart selects one incident branch. Every donor pulled back
  // from its finite receiver uses the same seed and its two differential
  // rays when that branch supplies the starting guess. Their intersections
  // with the exit remain fixed as the donor position moves.
  const seedRays=[],increment=1e-5;
  function mappedRay(uv,offset){
    if(uv===interiorRay.uv && offset in seedRays)return seedRays[offset];
    const site=offset===0?uv:offset===1?[uv[0]+increment,uv[1]]:[uv[0],uv[1]+increment];
    const result=ray(site);
    if(uv===interiorRay.uv)seedRays[offset]=result;
    return result;
  }
  function solve(q){
    const d=minus(q,view.p),z=dot(view.d,d);
    // A curved incident pencil can have several inverse images of one
    // point. Continue the particular image that reached this finite face.
    let uv=first.gate?.r>0?interiorRay.uv:
      [dot(d,view.r)/dot(view.r,view.r)/z,dot(d,view.v)/dot(view.v,view.v)/z];
    const fail=()=>{work.dustImageInverseMisses=(work.dustImageInverseMisses??0)+1;return [NaN,NaN];};
    function error(uv,offset=0){
      const r=mappedRay(uv,offset);if(!r)return null;
      const t=dot(exit.n,minus(q,r.p))/dot(exit.n,r.d);
      if(!Number.isFinite(t))return null;
      return [r.p[u]+r.d[u]*t-q[u],r.p[v]+r.d[v]*t-q[v]];
    }
    // Start within the actual crossed pencil when the straight-line initial
    // direction falls outside the ordered halfspaces of the finite prism.
    let e=error(uv);
    if(!e && uv!==interiorRay.uv){uv=interiorRay.uv;e=error(uv);}
    for(let i=0;i<12;i++){
      if(!e)return fail();
      const size=Math.hypot(...e);if(size<2e-8)return uv;
      const h=increment,f=error(uv,1),g=error(uv,2);if(!f||!g)return fail();
      const ax=(f[0]-e[0])/h,ay=(f[1]-e[1])/h,bx=(g[0]-e[0])/h,by=(g[1]-e[1])/h,det=ax*by-ay*bx;
      if(Math.abs(det)<1e-13)return fail();
      const dx=(by*e[0]-bx*e[1])/det,dy=(ax*e[1]-ay*e[0])/det;
      let step=1,advanced=false;
      while(step>=1/64){
        const next=[uv[0]-step*dx,uv[1]-step*dy],r=error(next);
        if(r && Math.hypot(...r)<size){uv=next;e=r;advanced=true;break;}step*=.5;
      }
      if(!advanced)return fail();
    }
    return fail();
  }
  function film(q){
    const key=q.join('/');if(!cache.has(key)){work.dustSecondInversions=(work.dustSecondInversions??0)+1;cache.set(key,solve(q));}
    return cache.get(key);
  }
  return {view,gate:first.gate,exit,mode:3,after,depth:first.depth,film,ray,bent:true};
}
function spherePencil(eye,s,order,work){
  const cache=new Map(),off=minus(eye.p,s.c),rr=s.r*s.r;
  function ray(uv){
    work.spherePencilTests=(work.spherePencilTests??0)+1;work.glassPathReconstructions++;
    const d=unit(plus(along(eye.d,eye.r,uv[0]),times(eye.v,uv[1]))),v=cross(off,d),disc=rr-dot(v,v);
    if(disc<=0)return null;
    const q=along(eye.p,d,-dot(off,d)-Math.sqrt(disc)),n=unit(minus(q,s.c));
    if(order<0)return {p:q,d:reflect(d,n)};
    const eta=1/s.mat[3],cos=-dot(d,n),ct=1-eta*eta*(1-cos*cos);
    if(ct<0)return null;
    const inside=along(times(d,eta),n,eta*cos-Math.sqrt(ct));
    if(order>0){
      // A ray in a homogeneous sphere stays in its meridian plane and
      // advances by the same central angle at every internal reflection.
      // Compose that rotation for the return selected by the visibility
      // program, including arbitrarily many internal reflections.
      const cosine=-dot(n,inside),tangent=along(inside,n,cosine),sine=Math.hypot(...tangent);
      const axis=sine>0?times(tangent,1/sine):[0,0,0];
      const turn=(order+1)*2*Math.atan2(cosine,sine),co=Math.cos(turn),si=Math.sin(turn);
      const radial=along(times(n,co),axis,si),across=along(times(n,-si),axis,co);
      const sinExit=s.mat[3]*sine;if(sinExit>=1)return null;
      work.sphericalReturnRotations=(work.sphericalReturnRotations??0)+1;work.glassPathReconstructions++;
      return {p:along(s.c,radial,s.r),d:along(times(radial,Math.sqrt(1-sinExit*sinExit)),across,sinExit)};
    }
    const exit=along(q,inside,-2*dot(minus(q,s.c),inside)),normal=unit(minus(s.c,exit));
    const c=-dot(normal,inside),k=1-s.mat[3]**2*(1-c*c);if(k<0)return null;
    work.glassPathReconstructions++;
    return {p:exit,d:along(times(inside,s.mat[3]),normal,s.mat[3]*c-Math.sqrt(k))};
  }
  function all(p){
    const id=p.join('/');if(!cache.has(id))cache.set(id,sphericalPointImages(s,eye,p,work,0,order));
    return cache.get(id);
  }
  return {ray,all,chart(key,route){
    return {view:eye,gate:s,exit:s,mode:order<0?1:3,route,key,bent:true,ray,
      depth:p=>dot(minus(p,eye.p),eye.d),after:p=>Math.hypot(...minus(p,s.c))-s.r,
      film:p=>{
        if(order<0 && Math.abs(Math.hypot(...minus(p,s.c))-s.r)<1e-8){
          if(dot(minus(p,s.c),minus(eye.p,p))<=0)return [NaN,NaN];
          const d=minus(p,eye.p),z=dot(d,eye.d);return [dot(d,eye.r)/dot(eye.r,eye.r)/z,dot(d,eye.v)/dot(eye.v,eye.v)/z];
        }
        const q=all(p).get(key);
        if(!q)work.dustLensEdgeMisses=(work.dustLensEdgeMisses??0)+1;
        return q??[NaN,NaN];
      }};
  }};
}
// A sphere's primary optical pencil occupies a disk in its tangent frame.
// Four supporting planes of that disk delimit a finite projective chart.
// The same lens and terminal plane give the same donor response through
// every visible region that lands on the plane, including disconnected faces.
function sphereDomain(basis,ball,order,passive){
  const offset=minus(ball.c,basis.p),distance=Math.hypot(...offset),axis=times(offset,1/distance);
  if(distance<=ball.r)return;
  const h=ball.r/Math.sqrt(distance*distance-ball.r*ball.r);
  const u=unit(cross(axis,Math.abs(axis[1])<.8?[0,1,0]:[1,0,0])),v=cross(axis,u);
  const rr=dot(basis.r,basis.r),vv=dot(basis.v,basis.v);
  function film(d){
    const z=dot(d,basis.d);if(z<=1e-6)return;
    return [dot(d,basis.r)/rr/z,dot(d,basis.v)/vv/z];
  }
  const square=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([a,b])=>film(plus(along(axis,u,h*a),times(v,h*b))));
  const center=film(axis);
  if(!center || square.some(p=>!p))return;
  // The lossless sphere gives every internal chord the same Fresnel
  // factor. The finite acceptance interval in impact parameter applies
  // to its entire return. Extend only this active annulus into the
  // unused portion of a connected region during witness construction.
  let inner=0,outer=h*(1-1e-7);
  const normalF=((ball.mat[3]-1)/(ball.mat[3]+1))**2;
  if(passive && order>0 && (1-normalF)**2*normalF**order<1e-5){
    const ratio=1/ball.mat[3],angles=significantAngles(ratio,order,1e-5*.25).at(-1);
    const tangent=theta=>{
      const s=ball.r/distance*Math.sin(theta);return s/Math.sqrt(1-s*s);
    };
    inner=tangent(Math.max(0,angles[0]));outer=Math.min(outer,tangent(angles[1]));
  }
  function limit(p){
    const d=plus(along(basis.d,basis.r,p[0]),times(basis.v,p[1]));
    const axial=dot(d,axis),lateral=along(d,axis,-axial),r=Math.hypot(...lateral);
    if(r>=axial*inner && r<axial*outer)return p;
    return film(r?along(axis,lateral,(r<axial*inner?inner:outer)/r):along(axis,u,inner));
  }
  return {square,center,limit};
}
// An inverse image of a tetrahedron edge can end at a fold before either
// world vertex has a visible image. Follow the forward pencil across the
// visibility polygon up to the named receiver or through its entry face.
// A leaf names every contributing tetrahedron and its endpoint expressions.
export function sphereDonorSections(basis,shapes,source,installed,work,incidences,workspace=donorWorkspace(source,source.bank,installed,work)){
  const pencils=new Map(),sections=new WeakMap(),meridians=new Map();
  const passive=shapes.every(s=>(s.kind!==1 && s.kind!==4) || s.mat.slice(0,3).every(v=>v<=1));
  const identity=q=>q;
  // Transmitting through a parallel sheet preserves the incident ray.
  // Reflecting in a planar sheet or mirror is an isometry of the entire
  // camera basis. All reachable suffixes therefore share the same sphere
  // pencil that would be observed from the unfolded virtual eye.
  const prefixes=new Map([['',basis]]),relative=new Map(),virtualSections=new Map();
  function unfolded(route){
    if(relative.has(route))return relative.get(route);
    const steps=route.split('/'),prefix=[];
    let start=0;
    for(;start<steps.length;start++){
      const [i,b]=steps[start].split(':').map(Number),s=shapes[i];
      if(s.r || (s.kind!==1 && s.kind!==4) || (s.kind===1 && b!==0))break;
      if(b===0)prefix.push(s);
    }
    const sphere=start>0 && start<steps.length && shapes[Number(steps[start].split(':')[0])];
    let delegate;
    if(sphere?.r>0 && sphere.kind===3){
      let eye=basis,path='';
      for(const mirror of prefix){
        path+=mirror.i+'/';
        if(!prefixes.has(path)){
          prefixes.set(path,dustViewChart(eye,mirror,1,work).view);work.glassPathReconstructions++;
        }
        eye=prefixes.get(path);
      }
      if(!virtualSections.has(eye))virtualSections.set(eye,eye===basis?section:sphereDonorSections(eye,shapes,source,installed,work,incidences,workspace));
      delegate={draw:virtualSections.get(eye),route:steps.slice(start).join('/')};
      work.unfoldedLensRoutes=(work.unfoldedLensRoutes??0)+1;
    }
    relative.set(route,delegate);return delegate;
  }
  function section(route,target,poly,donorDomain){
    if(!route || target?.r!==0)return;
    const delegated=unfolded(route);
    if(delegated){
      const field=delegated.draw(delegated.route,target,poly,donorDomain);
      if(field!==undefined)work.unfoldedLensDonorReads=(work.unfoldedLensDonorReads??0)+1;
      return field;
    }
    let pencil=pencils.get(route);
    if(pencil===undefined){
      const steps=route.split('/').map(pair=>pair.split(':').map(Number));
      const ball=shapes[steps[0][0]],last=steps.at(-1),entry=shapes[last[0]];
      pencil=null;
      if(ball.r>0 && ball.kind===3){
        const entering=!entry.r && entry.kind===3 && last[1]===1;
        const sheet=!entry.r && (entry.kind===4 || (entry.kind===1 && last[1]===0));
        const sphere=entering || sheet?steps.slice(0,-1):steps;
        let order;
        if(sphere.length===1 && sphere[0][1]===0)order=-1;
        else if(sphere.length>=2 && sphere.every(([id,b],i)=>id===ball.i &&
          b===Number(i===0 || i===sphere.length-1)))order=sphere.length-2;
        if(order!==undefined){
          const ray=spherePencil(basis,ball,order,work).ray;
          if(sheet)pencil={entry,ball,order,ray,sheet,reflected:last[1]===0};
          else if(entering)pencil={entry,ball,order,ray};
          else pencil={ball,order,ray,domain:sphereDomain(basis,ball,order,passive),fields:new Map()};
        }
      }
      pencils.set(route,pencil);
      if(pencil?.ball)pencil.far=source.farFrom(pencil.ball);
    }
    if(!pencil)return;
    // A return visible across the central pupil has a compact smooth
    // incident chart. Higher returns live in Fresnel-limited annuli.
    const normalF=((pencil.ball.mat[3]-1)/(pencil.ball.mat[3]+1))**2;
    const fullReturn=pencil.domain && pencil.order>0 && (1-normalF)**2*normalF**pencil.order>=1e-5;
    if(pencil.domain && pencil.order>0 && !fullReturn){
      // All weaker returns are subsets of the first one's physical
      // acceptance annulus. Share its whole field, including across folds.
      const bucket=passive && normalF>0 && normalF<1?
        Math.max(1,Math.floor(Math.log(1e-5/(1-normalF)**2)/Math.log(normalF))+1):0;
      const key=pencil.ball.i+'/'+target.i+'/'+bucket;
      if(!meridians.has(key)){
        const {volume,store,incidence,install}=workspace();
        const angles=bucket?significantAngles(1/pencil.ball.mat[3],bucket,1e-5*(1-1e-5)).at(-1):[0,Math.PI/2];
        const range=angles.map(theta=>pencil.ball.r*Math.sin(Math.max(0,theta)));
        const root=meridionalDonorField(basis,pencil.ball,target,volume,store,work,incidence,range);
        meridians.set(key,install(root));
      }
      work.meridionalDonorReads=(work.meridionalDonorReads??0)+1;
      return meridians.get(key);
    }
    if(((pencil.domain || pencil.entry) && pencil.order<=0) || fullReturn){
      const receivers=pencil.receivers??=new Map();
      if(!receivers.has(target)){
        const {volume,store,incidence,install}=workspace();
        const prepare=pencil.sheet?sheetLensDonors:pencil.entry?refractedDonorSection:fullReturn?contactDonorPupil:sphericalDonorReceiver;
        const root=prepare(basis,pencil,target,volume,store,work,incidence);
        receivers.set(target,root===undefined?undefined:install(root));
        if(fullReturn)work.sharedReturnPupils=(work.sharedReturnPupils??0)+1;
      }
      const root=receivers.get(target);
      if(root!==undefined){work.sphericalDonorReceiverReads=(work.sphericalDonorReceiverReads??0)+1;return root;}
    }
    if(pencil.sheet)return;
    if(!poly)return;
    if(pencil.entry && (target.kind!==3 || pencil.entry.mediumIndex!==target.mediumIndex || pencil.entry===target))return;
    // Distinct returns can fold several times over the same terminal.
    // Use the actual connected visibility section in the incident pupil.
    if(pencil.order>0 && pencil.domain)donorDomain=poly;
    const plane=pencil.domain?[...target.n,dot(target.n,target.c)].join('/'):null;
    let fields=pencil.fields,key=plane;
    if(plane && donorDomain){
      fields=sections.get(donorDomain);
      if(!fields){fields=new Map();sections.set(donorDomain,fields);}
      key=route+'/'+plane;
    }
    if(fields?.has(key)){
      work.sharedLensDonorReuses=(work.sharedLensDonorReuses??0)+1;
      return fields.get(key);
    }
    const {volume,store,incidence,install,signatures}=workspace();
    const mid=times(poly.reduce(plus,[0,0]),1/poly.length),seed=pencil.ray(mid);
    if(!seed || (pencil.entry && dot(seed.d,pencil.entry.n)>=0))return;
    const chart=pencil.entry?exitDustChart({view:basis,ray:pencil.ray},pencil.entry,{...seed,uv:mid},[],work):pencil;
    function rayAt(uv){
      const r=chart.ray(pencil.domain?pencil.domain.limit(uv):uv);
      const t=r?dot(target.n,minus(target.c,r.p))/dot(target.n,r.d):-1;
      if(t>0 && Number.isFinite(t))return {ray:r,end:t};
      // On the far side of a parallel direction the terminal plane is
      // behind the pencil. Continue the exterior dust field up to the last
      // possible medium there. Both limits at infinity see the same donors.
      return r && pencil.ball && !pencil.entry?{ray:r,end:pencil.far}:null;
    }
    function sample(uv){
      const path=rayAt(uv);
      if(!path)return {program:-1,signature:''};
      const {ray:r,end:t}=path;
      const at=pencil.ball && !pencil.entry?volume.outgoing(pencil.ball,r.p,r.d,t,target):volume(r.p,r.d,t,true);
      if(!signatures.has(at)){
        const donors=[];
        for(let i=0;at>=0 && i<store.read(at,0);i++){
          const list=store.read(at+1+i,3);
          if(list>=0)donors.push(list);
        }
        signatures.set(at,donors.join('/'));
      }
      return {program:-2-at,signature:signatures.get(at),ray:r,end:t};
    }
    const branch=(line,a,b)=>store.intern([[line.u,line.v,line.c,0],[a,b,0,0]]);
    if(plane && donorDomain){
      const corners=donorDomain,c=times(corners.reduce(plus,[0,0]),1/corners.length);
      const radius=Math.max(...pencil.domain.square.map(q=>Math.hypot(...minus(q,pencil.domain.center))));
      const span=Math.max(...corners.map(q=>Math.hypot(...minus(q,c))));
      let root=refineSourceRegion(corners,identity,sample,sample(c),branch,radius,work,
        {depth:Math.max(4,Math.min(11,Math.ceil(13+Math.log2(span/radius)))),steps:7,
          classify:incidence.classify,cut:incidence.cut,rayAt,splits:'sharedLensDonorSplits',unresolved:'unresolvedSharedLensSections'});
      if(root<0)root=store.intern([[0,0,0,0],[root,root,0,0]]);
      root=install(root);fields.set(key,root);work.visibleLensDonorFields=(work.visibleLensDonorFields??0)+1;
      return root;
    }
    if(plane){
      const {square,center}=pencil.domain;
      const sectors=square.map((p,i)=>[center,p,square[(i+1)%4]]);
      const width=Math.max(...square.map(p=>Math.hypot(...minus(p,center))));
      const roots=sectors.map(points=>{
        const c=times(points.reduce(plus,[0,0]),1/3);
        return refineSourceRegion(points,identity,sample,sample(c),branch,width,work,
          {depth:11,steps:7,classify:incidence.classify,cut:incidence.cut,rayAt,splits:'sharedLensDonorSplits',unresolved:'unresolvedSharedLensSections'});
      });
      function join(a,b,negative,positive,negativePoint){
        const line={u:a[1]-b[1],v:b[0]-a[0],c:a[0]*b[1]-a[1]*b[0]};
        return line.u*negativePoint[0]+line.v*negativePoint[1]+line.c<0?
          branch(line,negative,positive):branch(line,positive,negative);
      }
      const pair=(i,j)=>join(center,square[j],roots[i],roots[j],square[i]);
      let root=join(square[0],square[2],pair(0,1),pair(2,3),square[1]);
      if(root<0)root=store.intern([[0,0,0,0],[root,root,0,0]]);
      root=install(root);pencil.fields.set(plane,root);work.sharedLensDonorFields=(work.sharedLensDonorFields??0)+1;
      return root;
    }
    const metric=pencil.entry?'forwardSolidSections':'forwardSphereSections';work[metric]=(work[metric]??0)+1;
    const root=refineSourceRegion(poly,identity,sample,sample(mid),branch,1,work,
      {depth:pencil.entry?5:3,steps:pencil.entry?7:5,classify:incidence.classify,
        splits:'forwardDonorSplits',unresolved:'unresolvedForwardDonorSections'});
    return install(root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root);
  }
  return section;
}
export function visibleDustCharts(primary,overlays,shapes,basis,work,routes,curvedRows){
  const charts=new Map(),root=dustViewChart(basis,null,0,work);
  function add(chart,s,cell,h,p,d){
    // A planar patch on a rounded box has an exact constant support.
    // For a curved terminal keep all donor edge events up to the far bound.
    let tag='',n=s.n,c=s.c,curved=false;
    if(s.r<0 && h.face>=0 && [1,2,4].includes(h.face&7)){
      const k=Math.log2(h.face&7),sign=(h.face&(8<<k))?-1:1;
      n=times(s.v[k],sign);c=along(s.c,n,s.half[k]);tag='/flat'+(h.face&63);
    }else if(s.r){
      n=unit(minus(chart.view.p,s.c));const radius=s.r>0?s.r:Math.hypot(...s.half);
      c=along(s.c,n,-radius);tag='/curve';curved=true;
    }
    const key=[chart.mode,chart.gate?.i,chart.route,chart.key,s.i,tag,Math.sign(dot(n,minus(p,c)))].join('/');
    if(!charts.has(key))charts.set(key,{chart,s,c,n,curved,originSide:Math.sign(dot(n,minus(p,c))),polys:[]});
    charts.get(key).polys.push(cell.poly);
  }
  const pencil=new Map();
  for(const [cells,initial] of [[primary,true],[overlays,false]])for(const cell of cells){
    const uv=times(cell.poly.reduce(plus,[0,0]),1/cell.poly.length);
    const {p,d}=root.ray(uv),h=nearestSurface(shapes,p,d,-1,work),s=shapes[h.id];
    if(!s)continue;
    if(initial){add(root,s,cell,h,p,d);continue;}
    if(s.r || ![1,3,4].includes(s.kind))continue;
    for(const mode of s.kind===1?[1]:[1,2]){
      const name=s.i+'/'+mode;
      if(!pencil.has(name))pencil.set(name,dustViewChart(basis,s,mode,work));
      const chart=pencil.get(name),ray=chart.ray(uv);if(!ray)continue;
      const hit=nearestSurface(shapes,ray.p,ray.d,s.i,work),target=shapes[hit.id];
      if(!target)continue;
      add(chart,target,cell,hit,ray.p,ray.d);
      if(mode===2 && s.kind===3 && target.kind===3 && !target.r && s.mediumIndex===target.mediumIndex){
        let interior=ray,face=target,h=hit,key=s.i+':1';
        const bounces=[],seen=new Set(),pairs=new Set();
        while(face && face.kind===3 && !face.r && s.mediumIndex===face.mediumIndex){
          const eta=h.side?face.mat[3]:1/face.mat[3],cos=Math.abs(dot(face.n,interior.d));
          if(eta*eta*(1-cos*cos)<1){
            key+='/'+face.i+':1';
            if(!pencil.has(key)){
              const next=exitDustChart(chart,face,{...interior,uv},bounces.slice(),work);
              next.route=routes.size;routes.set(key,next.route);pencil.set(key,next);
            }
            const next=pencil.get(key),outside=next.ray(uv);
            if(outside){
              const onward=nearestSurface(shapes,outside.p,outside.d,face.i,work),receiver=shapes[onward.id];
              if(receiver)add(next,receiver,cell,onward,outside.p,outside.d);
            }
            break;
          }
          const q=along(interior.p,interior.d,h.t),d=reflect(interior.d,face.n);
          const state=[face.i,...q,...d].map(v=>Math.round(v*1e8)).join('/');
          const pair=(bounces.at(-1)?.i??s.i)+'/'+face.i;
          if(seen.has(state) || pairs.has(pair)){work.recurrentDustCharts=(work.recurrentDustCharts??0)+1;break;}
          pairs.add(pair);seen.add(state);
          work.glassPathReconstructions++;bounces.push(face);key+='/'+face.i+':0';
          interior={p:q,d};h=nearestSurface(shapes,q,d,face.i,work);face=shapes[h.id];
        }
      }
    }
  }
  // The sphere's limb and optical continuation charts already cut these
  // regions. Inside each one select the actual inverse-image root of the
  // visible material point. Donor edges use that same Snell branch.
  const completePupils=new Map();
  for(const cell of curvedRows??[]){
    if(!cell.curved)continue;
    const uv=times(cell.poly.reduce(plus,[0,0]),1/cell.poly.length),rootRay=root.ray(uv);
    const h=nearestSurface(shapes,rootRay.p,rootRay.d,-1,work),s=shapes[h.id];
    if(!s || s.kind!==3 || s.r<=0)continue;
    for(const order of [-1,0]){
      const name='sphere/'+s.i+'/'+order;
      if(!pencil.has(name))pencil.set(name,spherePencil(basis,s,order,work));
      const lens=pencil.get(name),ray=lens.ray(uv);if(!ray)continue;
      const hit=nearestSurface(shapes,ray.p,ray.d,s.i,work),receiver=shapes[hit.id];if(!receiver)continue;
      if(!completePupils.has(s))completePupils.set(s,s.mat[3]>=1 && Boolean(sphereDomain(basis,s)));
      const prepared=completePupils.get(s) && !receiver.r;
      const interior=receiver.kind===3 && !receiver.r && !hit.side;
      if(prepared && (!interior || uniqueLensEntry(basis,s,order,receiver))){
        work.sharedPupilRasterExclusions=(work.sharedPupilRasterExclusions??0)+1;continue;
      }
      const actual=along(ray.p,ray.d,hit.t),roots=lens.all(actual);
      let key,best=Infinity;
      for(const [id,image] of roots){
        const dist=Math.hypot(...minus(image,uv));if(dist<best){key=id;best=dist;}
      }
      if(best>1e-5){work.unresolvedDustLensRoots=(work.unresolvedDustLensRoots??0)+1;continue;}
      const path=s.i+':1/'+s.i+':1';
      if(order===0 && !routes.has(path))routes.set(path,routes.size);
      const chart=lens.chart(key,order===0?routes.get(path):undefined);
      if(!prepared)add(chart,receiver,cell,hit,ray.p,ray.d);
      if(!interior)continue;
      // Pull the settled donor tetrahedra inside a faceted dielectric
      // through both the plane and the sphere image. A stable exit owner
      // alone does not select the donors along this changing chord.
      const route=(order<0?s.i+':0':path)+'/'+receiver.i+':1';
      const nameInside=route+'/'+key;
      if(!pencil.has(nameInside)){
        if(!routes.has(route))routes.set(route,routes.size);
        const inside=exitDustChart(chart,receiver,{...ray,uv},[],work);
        inside.gate=receiver;inside.origin=receiver;inside.key=key;inside.route=routes.get(route);
        pencil.set(nameInside,inside);
        work.sphereSolidDonorCharts=(work.sphereSolidDonorCharts??0)+1;
      }
      const inside=pencil.get(nameInside),chord=inside.ray(uv);if(!chord)continue;
      const end=nearestSurface(shapes,chord.p,chord.d,receiver.i,work),exit=shapes[end.id];
      if(exit && !exit.r && exit.kind===3 && exit.mediumIndex===receiver.mediumIndex)
        add(inside,exit,cell,end,chord.p,chord.d);
    }
  }
  return charts.values();
}
