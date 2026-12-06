import {packedDifference,packedDot,packedCross,packedHeight,packedMix,packedWedge} from './packed-aperture-math.js';
import {materialSourceCandidates} from './material-source-cones.js';
import {gateEdgeOrders} from './source-edge-orders.js';
import {prepareUnionIntervals,coveredMaskIntervals} from './union-intervals.js';
import {dualContourCorners} from './dual-contour-corners.js';
import {prepareUnionTerms,unionSegments} from './union-segments.js';
import {apertureArithmetic,interpolantCorner} from './aperture-arithmetic.js';
import {enclosedPoint} from './glazed-enclosures.js';
// Compile the exposed boundary of a finite light at a region's interior ray.
// Each endpoint is the intersection of two named supporting lines. At display
// time their positions vary with the receiver; no blocker list is traversed.
import {plus,minus,times,dot,cross,along,unit,reflect} from './region-geometry.js';
const determinant=(a,b)=>a[0]*b[1]-a[1]*b[0];
const stable={dot,height:(l,p)=>l[0]*p[0]+l[1]*p[1]+l[2],round:x=>x,mix:(a,b,t)=>a+t*(b-a),wedge:determinant};
const packed={dot:packedDot,height:packedHeight,round:Math.fround,mix:packedMix,wedge:packedWedge};
export function apertureCompiler(shapes,bank,layout,store,work,zones,domains,fieldCache={}){
  const candidates=fieldCache.materialSourceCandidates??=new Map();
  const hemispheres=fieldCache.hemisphereCandidates??=new Map();
  const {intern}=store,paths=[];let arithmetic=stable,interpolantOrders,machineEvents,boundaryOwner,conditioning;
  for(let j=0;j<layout.paths;j++){
    const off=4*(layout.base+j),lamp=shapes[bank[off]],mirror=shapes[bank[off+1]],gate=shapes[bank[off+2]-1];
    const fold=q=>mirror?plus(mirror.c,reflect(minus(q,mirror.c),mirror.n)):q;
    let c=lamp.c,u=times(minus(lamp.v[1],lamp.v[0]),.5),v=times(minus(lamp.v[3],lamp.v[0]),.5),n=lamp.n;
    if(mirror){c=fold(c);[u,v]=[reflect(v,mirror.n),reflect(u,mirror.n)];n=reflect(n,mirror.n);}
    // Compare the rounding of a world-space angular support with the
    // normalized emitter-edge envelope. Large sources retain continuous
    // material geometry; narrow sources resolve the packed field's
    // interpolation order when coordinate rounding is optically visible.
    const radius=Math.hypot(...cross(u,v))/Math.max(Math.hypot(...u),Math.hypot(...v));
    const range=shapes.reduce((v,s)=>s.emissive?v:Math.max(v,Math.hypot(...minus(c,s.c))+Math.hypot(...minus(s.hi,s.lo))*.5),0);
    paths.push({lamp,mirror,gate,c,u,v,n,fold,arithmetic:range*2**-24>2e-6*radius?packed:stable});
  }
  const vector=v=>intern([[...v,0]]);
  const fixed=(x,y,z)=>intern([[0,x,y,z]]);
  const source=[fixed(1,0,1),fixed(0,1,1),fixed(-1,0,1),fixed(0,-1,1)];
  const square=[[-1,-1],[1,-1],[1,1],[-1,1]].map((uv,j)=>({uv,line:source[j],corner:j}));
  const knownZones=new Map(),unionFrames=[];
  const horizon=intern([[2,0,0,0]]),kernelHorizon=intern([[6,0,0,0]]);
  function clipped(poly,id,coeff,orientation=1){
    work.shadowClips++;
    if(conditioning?.lines && typeof id==='number')conditioning.lines.set(id,coeff.map(v=>orientation*v));
    if(!poly.length)return poly;
    // Every operand is a subset of the finite source square.
    const radius=Math.abs(coeff[0])+Math.abs(coeff[1]);
    const guard=3e-7*(Math.abs(coeff[2])+radius);
    if(coeff[2]>=radius+guard)return poly;
    if(coeff[2]<-radius-guard)return [];
    if(interpolantOrders && typeof id==='number'){
      // A surviving interpolation can switch parents before the final
      // silhouette changes. Record the incident supports of every input
      // corner on the actual ordered arithmetic path.
      for(let i=0;i<poly.length;i++){
        const a=poly[i].line,b=poly[(i+1)%poly.length].line;
        if(typeof a!=='number' || typeof b!=='number' || a===b || a===id || b===id)continue;
        const ids=[a,b,id].sort((x,y)=>x-y);
        interpolantOrders.set(ids.join('/'),ids);
      }
    }
    let inside=0;
    const heights=poly.map(({uv})=>arithmetic.height(coeff,uv));
    if(machineEvents){
      const simple=typeof id==='number',axis=simple?id:-1;
      const key=simple?id:'w'+interpolantCorner(store,id.a)+'/'+interpolantCorner(store,id.b);
      for(let i=0;i<poly.length;i++){
        const vertex=poly[i];
        machineEvents.set(key+'/'+interpolantCorner(store,vertex),{axis,owner:boundaryOwner,edge:simple?undefined:id,vertex,sign:Number(orientation*heights[i]>=0)});
      }
    }
    for(const h of heights)inside+=Number(h>=0);
    if(!inside)return [];
    if(inside===poly.length)return poly;
    const out=[];
    for(let i=0;i<poly.length;i++){
      const next=(i+1)%poly.length,a=poly[i],b=poly[next],da=heights[i],db=heights[next];
      if(da>=0)out.push(a);
      if(da*db<0){
        const t=arithmetic.round(da/arithmetic.round(da-db));
        out.push({uv:[arithmetic.mix(a.uv[0],b.uv[0],t),arithmetic.mix(a.uv[1],b.uv[1],t)],a,b,support:id,line:da<0?id:b.line});
      }
    }
    return out;
  }
  const line=(l,n,q)=>[arithmetic.dot(l.u,n),arithmetic.dot(l.v,n),arithmetic.dot(arithmetic===packed?packedDifference(l.c,q):minus(l.c,q),n)];
  // Precompute every fixed supporting plane once. For a silhouette edge AB
  // its normal at P is (B-A) x (P-A). The depth term can use C-A because
  // the same normal is orthogonal to P-A. Only P varies between receivers.
  function template(l,s,leg,side){
    const cache=l.templates??=new Map(),key=6*s.i+(leg+1)*2+Number(side>0);
    if(cache.has(key))return cache.get(key);
    const fold=leg<0,point=q=>fold?l.fold(q):q,dir=n=>fold?reflect(n,l.mirror.n):n;
    function fixedPlane(n,q){
      return {coeff:line(l,n,q),addr:intern([[3,vector(n),vector(q),0]])};
    }
    function edge(a,b){
      const addr=intern([[1,vector(a),vector(b),0]]);
      if(arithmetic===packed)return {a,b,addr};
      const ab=minus(b,a);
      return {a,b,addr,u:cross(l.u,ab),v:cross(l.v,ab),c:cross(minus(l.c,a),ab)};
    }
    let t;
    if(s.r<0){
      let faces=s.faces,edges=s.edges;
      if(leg){
        const descriptor=4*(s.hullTable+1+l.mirror.i),base=bank[descriptor+Number(side>0)];
        if(base<0){cache.set(key,null);return null;}
        const [fs,nf,es,ne]=bank.subarray(4*base,4*base+4);
        faces=Array.from({length:nf},(_,i)=>Array.from(bank.subarray(4*(fs+i),4*(fs+i)+4)));
        edges=Array.from({length:ne},(_,i)=>{
          const k=4*(es+2*i);
          return {a:Array.from(bank.subarray(k,k+3)),b:Array.from(bank.subarray(k+4,k+7)),left:bank[k+3],right:bank[k+7]};
        });
      }
      t={contours:new Map(),faces:faces.map(f=>{
        const n=f.slice(0,3),v=dir(n),sc=leg<0?l.fold(l.c):l.c;
        const addr=intern([[9,intern([f]),leg<0?l.mirror.i:-1,0]]);
        const coeff=[-arithmetic.dot(v,l.u),-arithmetic.dot(v,l.v),arithmetic.round(f[3]-arithmetic.dot(n,sc))];
        const radius=Math.abs(coeff[0])+Math.abs(coeff[1]);
        return {n,h:f[3],coeff,addr,whole:coeff[2]>=radius,empty:coeff[2]<-radius};
      }),edges:edges.map(e=>({...edge(point(e.a),point(e.b)),left:e.left,right:e.right}))};
    }else if(!s.r){
      const c=point(s.c),n=dir(s.n);
      let vs=s.v.map(point);if(fold)vs.reverse();
      if(leg){
        const list=[];
        for(let i=0;i<vs.length;i++){
          const a=vs[i],b=vs[(i+1)%vs.length],da=side*leg*dot(l.mirror.n,minus(a,l.mirror.c)),db=side*leg*dot(l.mirror.n,minus(b,l.mirror.c));
          if(da>=0)list.push(a);if(da*db<0)list.push(along(a,minus(b,a),da/(da-db)));
        }
        vs=list;
      }
      t=vs.length>=3?{n,c,positive:fixedPlane(n,c),negative:fixedPlane(times(n,-1),c),
        edges:vs.map((a,i)=>edge(a,vs[(i+1)%vs.length]))}:null;
    }else{
      t={c:point(s.c),depth:intern([[5,s.i,fold?l.mirror.i:-1,0]]),
        horizon:intern([[7,s.i,fold?l.mirror.i:-1,0]]),
        edges:Array.from({length:24},(_,i)=>intern([[4,s.i,i,fold?l.mirror.i:-1]]))};
    }
    cache.set(key,t);return t;
  }
  function footprint(l,p,s,base,leg=0,side=0){
    const t=template(l,s,leg,side);if(!t)return [];
    let poly=base;
    function apply(edge,sign){
      if(edge.u){
        const v=minus(p,edge.a);
        poly=clipped(poly,edge.addr,[sign*dot(edge.u,v),sign*dot(edge.v,v),sign*dot(edge.c,v)],sign);return;
      }
      const a=packedDifference(edge.a,p),b=packedDifference(edge.b,p),n=packedCross(a,b);
      const coeff=line(l,times(n,sign),p);
      if(conditioning && s.r<0){
        if(conditioning.alternate?.owner===s.i && conditioning.alternate.axis===edge.addr){
          if(conditioning.alternate.omit){conditioning.before=poly;return;}
          const delta=conditioning.alternate.delta;
          for(let k=0;k<3;k++)coeff[k]=Math.fround(coeff[k]+sign*delta[k]);
        }else if(conditioning.supports){
          const range=Math.max(Math.hypot(...a),Math.hypot(...b)),magnitude=Math.hypot(...n);
          const angular=range*range*2**-23/Math.max(magnitude,1e-30);
          // Only an angular error comparable to the body's smallest
          // extent can remove a macroscopic part of its silhouette.
          if(angular*range>Math.min(...s.half) && angular>(conditioning.supports.get(s.i)?.angular??0)){
            const error=range*range*2**-22;
            const uncertainty=[l.u,l.v,minus(l.c,p)].map(v=>error*Math.hypot(...v));
            conditioning.supports.set(s.i,{axis:edge.addr,angular,coeff:coeff.map(v=>sign*v),uncertainty});
          }
        }
      }
      poly=clipped(poly,edge.addr,coeff,sign);
    }
    if(s.r<0){
      const q=leg<0?l.fold(p):p;
      let flags=0,wide;
      if(t.faces.length>32)wide=new Uint8Array(t.faces.length);
      for(let i=0;i<t.faces.length;i++){
        const f=t.faces[i];if(arithmetic.dot(f.n,q)<=arithmetic.round(f.h+arithmetic.round(1e-7)))continue;
        if(f.empty)return [];
        if(wide)wide[i]=1;else flags|=1<<i;
      }
      const key=wide?wide.join(''):flags;
      let contour=t.contours.get(key);
      if(!contour){
        const visible=i=>wide?wide[i]:(flags>>>i)&1;
        const planes=t.faces.filter((f,i)=>!f.whole && visible(i)),edges=[];
        for(const e of t.edges){
          const sign=visible(e.right)-visible(e.left);
          if(sign)edges.push([e,leg<0?-sign:sign]);
        }
        contour={planes,edges};t.contours.set(key,contour);
      }
      for(const f of contour.planes){poly=clipped(poly,f.addr,f.coeff);if(poly.length<3)return [];}
      for(const [edge,sign] of contour.edges){apply(edge,sign);if(poly.length<3)return [];}
    }else if(!s.r){
      const h=dot(t.n,minus(t.c,p));if(Math.abs(h)<2e-7)return [];
      const sign=Math.sign(h),plane=h>0?t.positive:t.negative;
      if(plane.coeff[2]+Math.abs(plane.coeff[0])+Math.abs(plane.coeff[1])<2e-7)return [];
      poly=clipped(poly,plane.addr,plane.coeff);
      for(const e of t.edges){if(poly.length<3)return [];apply(e,sign);}
    }else{
      const delta=minus(t.c,p),d2=dot(delta,delta),clearance=Math.sqrt(d2)-s.r,tol=4e-8*Math.max(1,s.r);
      if(!leg || side*leg*dot(l.mirror.n,minus(p,l.mirror.c))>=0){
        for(const contact of s.contactLinks)if(Math.hypot(...minus(p,contact.q))<4e-7){
          const normal=times(contact.direction,-1);return clipped(poly,intern([[8,vector(normal),0,0]]),line(l,normal,p));
        }
        if(clearance < -tol)return base;
        if(clearance<=tol)return clipped(poly,t.horizon,line(l,delta,p));
      }
      if(d2<=s.r*s.r)return [];
      const n=unit(delta),u=unit(cross(Math.abs(n[1])<.8?[0,1,0]:[1,0,0],n)),v=cross(n,u);
      const factor=1-s.r*s.r/d2,r=s.r*Math.sqrt(factor),c=along(p,delta,factor);
      poly=clipped(poly,t.depth,line(l,n,c));
      const vs=Array.from({length:24},(_,i)=>plus(along(c,u,r*Math.cos(i*Math.PI/12)),times(v,r*Math.sin(i*Math.PI/12))));
      for(let j=0;j<24 && poly.length>=3;j++){
        const axis=cross(minus(vs[j],p),minus(vs[(j+1)%24],p));
        poly=clipped(poly,t.edges[j],line(l,axis,p));
      }
    }
    return poly;
  }
  function materialZone(p,s,j){
    if(!zones || s.nd!==1)return -1;
    const h=4*(s.i*layout.paths+j),box=4*zones[h+3];let node=zones[h];
    if(node<0)return -1;
    const x=p[zones[h+1]%4],y=p[zones[h+2]];
    if(x<zones[box]||x>zones[box+1]||y<zones[box+2]||y>zones[box+3])return -1;
    while(zones[4*node+3]>=0){
      const i=4*node;node=zones[i+(zones[i]*x+zones[i+1]*y+zones[i+2]>=0?3:4)];
    }
    return zones[4*node]>=0?node:-1;
  }
  function edges(poly,sign){
    return poly.map((v,i)=>[poly[(i+1)%poly.length].line,v.line,poly[(i+2)%poly.length].line,sign]);
  }
  function sourceCone(l,p,base){
    const uv=base.map(b=>b.uv),lo=[0,1].map(k=>Math.min(...uv.map(q=>q[k]))-1e-6);
    const hi=[0,1].map(k=>Math.max(...uv.map(q=>q[k]))+1e-6);
    const center=minus(l.c,p),corners=[[lo[0],lo[1]],[hi[0],lo[1]],[hi[0],hi[1]],[lo[0],hi[1]]]
      .map(([u,v])=>along(along(center,l.u,u),l.v,v));
    const inner=times(plus(corners[0],corners[2]),.5),planes=[];
    function plane(q,n){const v=unit(n);planes.push([v[0],v[1],v[2],dot(q,v)-2e-6]);}
    plane(p,times(l.n,-1));plane(l.c,l.n);
    for(let i=0;i<4;i++){
      const n=cross(corners[i],corners[(i+1)%4]);plane(p,dot(n,inner)>=0?n:times(n,-1));
    }
    return planes;
  }
  function outside(s,planes){
    for(const [x,y,z,h] of planes){
      if(x*(x>0?s.hi[0]:s.lo[0])+y*(y>0?s.hi[1]:s.lo[1])+z*(z>0?s.hi[2]:s.lo[2])<h)return true;
    }
    return false;
  }
  function maskArea(poly,math){
    let signed=0,previous;
    for(let i=1;i<poly.length;i++){
      const delta=minus(poly[i].uv,poly[0].uv).map(math.round);
      if(previous)signed=math.round(signed+math.wedge(previous,delta));
      previous=delta;
    }
    return signed;
  }
  function maskBounds(poly,id){
    poly.lo=[0,1].map(k=>Math.min(...poly.map(p=>p.uv[k])));
    poly.hi=[0,1].map(k=>Math.max(...poly.map(p=>p.uv[k])));
    poly.owner=id;return poly;
  }
  function compile(p,n,owner,l,j,wo,report){
    const delta=minus(l.c,p);
    if(l.mirror===shapes[owner] || dot(l.n,delta)>=0 || dot(n,delta)+Math.abs(dot(n,l.u))+Math.abs(dot(n,l.v))<=0)return [];
    if(l.mirror && domains?.folded.has(l.lamp.i+'/'+l.mirror.i))return [];
    if(!l.gate && !l.mirror && domains?.boxes.get(l.lamp.i)?.some(b=>enclosedPoint(b,p,n,shapes[owner])))return [];
    const side=l.mirror?Math.sign(dot(l.mirror.n,minus(p,l.mirror.c))):0;
    if(l.mirror && side*dot(l.mirror.n,minus(l.c,l.mirror.c))>=0)return [];
    let base=square;
    const zone=materialZone(p,shapes[owner],j);
    if(zone>=0){
      work.settledApertureRegions=(work.settledApertureRegions??0)+1;
      const mode=zones[4*zone];if(report)report.zone=mode;if(mode===0)return [];if(mode===1)return edges(base,1);
      if(knownZones.has(zone))return knownZones.get(zone);
      const id=zones[4*zone+2],sheet=zones[4*zone+1]===0;
      const a=sheet?shapes[Math.floor(id/4)].v[id%4]:Array.from(bank.subarray(4*id,4*id+3));
      const b=sheet?shapes[Math.floor(id/4)].v[(id+1)%4]:Array.from(bank.subarray(4*id+4,4*id+7));
      const addr=intern([[1,vector(a),vector(b),0]]),bits=zones[4*zone+5],poly=[];
      for(let k=0;k<4;k++){
        const next=(k+1)%4;if(bits&(1<<k))poly.push(base[k]);
        if(((bits>>k)^(bits>>next))&1)poly.push({a:base[k],b:base[next],support:addr});
      }
      const result=apertureArithmetic(store,mode===2?[[poly,1]]:[[base,1],[poly,-1]],work);
      knownZones.set(zone,result);return result;
    }
    base=clipped(base,horizon,line(l,n,p));
    if(shapes[owner].nd>1 && wo){
      const s=shapes[owner],cos=Math.max(0,Math.min(1,dot(n,wo))),y=63*Math.sqrt(1-cos);
      const i=Math.min(62,Math.floor(y)),f=y-i,at=4*(s.kernel+2*i);
      const v=cos>.9999999?unit(cross(Math.abs(n[1])<.8?[0,1,0]:[1,0,0],n)):unit(along(wo,n,-cos));
      const axis=along(times(v,bank[at+1]*(1-f)+bank[at+9]*f),n,bank[at+3]*(1-f)+bank[at+11]*f);
      base=clipped(base,kernelHorizon,line(l,axis,p));
    }
    for(const gate of [l.mirror,l.gate])if(gate && base.length>=3)base=footprint(l,p,gate,base);
    if(base.length<3)return [];
    const cone=l.mirror?null:sourceCone(l,p,base);
    const masks=[];work.lightingBlockerSearches+=l.mirror?2:1;
    const key=owner*layout.paths+j;
    if(!candidates.has(key))candidates.set(key,materialSourceCandidates(shapes,owner,l,work));
    let allowed=candidates.get(key);
    const receiver=shapes[owner];
    if(!receiver.r){
      const sided=2*key+Number(dot(receiver.n,n)<0);
      if(!hemispheres.has(sided)){
        // A first-leg obstruction behind the receiver tangent plane has
        // no projected area in its emitting hemisphere. Zero-area contact
        // sheets otherwise acquire a numerical polygon at the horizon.
        const front=allowed[0].filter(body=>{
          work.lightingBlockerCandidates++;
          if(body.r>0)return dot(n,minus(body.c,receiver.c))+body.r>0;
          if(body.r<0){
            const h=body.half.reduce((d,v,k)=>d+Math.abs(dot(n,body.v[k]))*(v+body.r),-body.r);
            return dot(n,minus(body.c,receiver.c))+h>0;
          }
          return body.v.some(q=>dot(n,minus(q,receiver.c))>0);
        });
        work.lightingBlockerSearches++;
        hemispheres.set(sided,[front,...allowed.slice(1)]);
      }
      allowed=hemispheres.get(sided);
    }
    if(report?.edgeOwners){
      report.allowed=allowed.map(a=>a.map(s=>s.i));report.beforeHemisphere=candidates.get(key).map(a=>a.map(s=>s.i));
      report.base=base.map(v=>v.uv);report.blockers={};
    }
    for(let leg=0;leg<=(l.mirror?1:0);leg++)for(const s of allowed[leg]){
      if(s===l.gate||s===l.mirror||(!leg&&s.i===owner)||(s===l.lamp&&(!l.mirror||leg)))continue;
      if(l.gate && bank[4*(l.gate.gateTable+s.i)]>0)continue;
      if(!leg && receiver.r===0 && s.r===0 && Math.abs(dot(receiver.n,s.n))===1 &&
        dot(receiver.n,minus(s.c,receiver.c))===0)continue;
      work.lightingBlockerCandidates++;
      if(cone && outside(s,cone)){if(report?.blockers)report.blockers[s.i]='outside source cone';continue;}
      if(l.mirror && s.vertices.every(q=>side*dot(l.mirror.n,minus(q,l.mirror.c))< -1e-6))continue;
      // The settled field forms each short rounded-hull edge by crossing
      // its two eye-relative endpoints in packet precision. At grazing
      // incidence cancellation can rotate this support appreciably even
      // for a broad source. Prepare that same silhouette before the union.
      const sourceArithmetic=arithmetic;
      boundaryOwner=s.i;
      if(s.r<0)arithmetic=packed;
      const poly=footprint(l,arithmetic===packed?p.map(Math.fround):p,s,base,l.mirror?1-2*leg:0,side);
      if(conditioning?.alternate?.owner===s.i)conditioning.vertices=poly;
      arithmetic=sourceArithmetic;
      if(report?.blockers)report.blockers[s.i]=poly.map(v=>v.uv);
      if(poly.length<3)continue;
      if(poly.length===base.length && base.every((q,i)=>q.uv[0]===poly[i].uv[0] && q.uv[1]===poly[i].uv[1])){
        if(report)report.fullBlocker=s.i;return [];
      }
      // The packet accumulates triangles about the first point. An
      // origin-based shoelace sum loses an entire thin positive mask when
      // consecutive corners are near the same distant emitter edge.
      if(maskArea(poly,arithmetic)<=1e-12)continue;
      if(report)(report.partial??=[]).push(s.i);
      masks.push(maskBounds(poly,s.i));
    }
    // The original closed-contour equation accumulates each polygon before
    // including or subtracting it. Preserve that grouping and its float
    // interpolation order for the selected source and blocker contours.
    if(masks.length<=6 && masks.reduce((sum,poly)=>sum+poly.length,0)<=layout.contourCapacity){
      const groups=[[base,1]];
      function intersection(subject,other){
        let poly=subject;
        for(let i=0;i<other.length && poly.length>=3;i++){
          const a=other[i],b=other[(i+1)%other.length],d=minus(b.uv,a.uv).map(arithmetic.round);
          poly=clipped(poly,{a,b},[-d[1],d[0],arithmetic.wedge(d,times(a.uv,-1))]);
        }
        return poly;
      }
      if(masks.length>3){
        // The field sums subsets in mask order. Retain the clipping history
        // of each subset's prefix when appending its last mask.
        const pieces=[base];
        for(let set=1;set<1<<masks.length;set++){
          const last=31-Math.clz32(set),rest=set^(1<<last);
          const poly=pieces[rest].length>=3?intersection(pieces[rest],masks[last]):[];
          pieces.push(poly);
          if(poly.length>=3){
            let parity=0;for(let bits=set;bits;bits&=bits-1)parity^=1;
            groups.push([poly,parity?-1:1]);
          }
        }
      }else for(let j=0;j<masks.length;j++){
        groups.push([masks[j],-1]);
        for(let i=0;i<j;i++){
          const pair=intersection(masks[j],masks[i]);groups.push([pair,1]);
          if(j===2 && i===1 && pair.length>=3)groups.push([intersection(pair,masks[0]),-1]);
        }
      }
      if(report?.topology){
        const lineOf=line=>typeof line==='number'?line:lineOf(line.b.line);
        const contours=[];
        for(const [poly,sign] of groups){
          const lines=poly.map(v=>lineOf(v.line)).filter((v,i,a)=>v!==a[(i+1)%a.length]);
          if(lines.length<3)continue;
          const start=lines.indexOf(Math.min(...lines));
          contours.push(sign+':'+lines.slice(start).concat(lines.slice(0,start)).join(','));
        }
        report.signature=contours.sort().join('/');
      }
      if(masks.length>3 && arithmetic===stable && !l.mirror && shapes[owner].nd===1){
        // A subset of sources or masks is convex. Its vertices lie at
        // intersections of two original supporting lines, even if the
        // sequential clipping ancestry of that vertex changes in the cell.
        const lineOf=v=>typeof v==='number'?v:lineOf(v.b.line);
        const pieces=[];
        for(const [poly,sign] of groups){
          const sides=poly.map(v=>lineOf(v.line)).filter((e,i,all)=>e!==all[(i+1)%all.length]);
          if(sides.length<3)continue;
          const terms=sides.map((e,i)=>[e,sides[(i+sides.length-1)%sides.length],sides[(i+1)%sides.length],1]);
          pieces.push([store.references(terms),sign,0,0]);
        }
        const count=pieces.reduce((n,a)=>n+store.read(a[0],0),0);
        work.supportedSubsetPlans=(work.supportedSubsetPlans??0)+1;
        return {address:store.references(pieces,-3,count),edges:count};
      }
      // On a narrow emitter the packed clip ancestry preserves aperture
      // coordinates more accurately than crossing the two projected lines.
      const conditionedCorners=arithmetic===stable && masks.length>0 && !l.mirror && shapes[owner].nd===1;
      const result=apertureArithmetic(store,groups,work,conditionedCorners);if(result)return result;
    }
    if(conditioning?.supports && l.gate && !l.mirror && receiver.nd===1){
      // A perturbation of one nearly singular silhouette at this material
      // point leaves the finite gate and every other footprint identical.
      // Only its own exposed intervals are needed by its regional selector.
      const preparedMath=arithmetic;
      conditioning.variant=(id,alternate)=>{
        const state=[arithmetic,conditioning,machineEvents,interpolantOrders,boundaryOwner];
        try{
          arithmetic=packed;conditioning={alternate,contours:new Map()};
          machineEvents=alternate.omit?undefined:new Map();interpolantOrders=undefined;boundaryOwner=id;
          const poly=footprint(l,p.map(Math.fround),shapes[id],base);
          work.isolatedMaskProjections=(work.isolatedMaskProjections??0)+1;
          if(alternate.omit){
            const corners=dualContourCorners(poly,masks,id),seen=new Set(corners.map(v=>interpolantCorner(store,v)));
            for(const v of conditioning.before??[])if(!seen.has(interpolantCorner(store,v)))corners.push(v);
            return {vertices:poly,corners};
          }
          arithmetic=preparedMath;
          if(poly.length===base.length && base.every((v,i)=>v.uv.every((x,k)=>x===poly[i].uv[k])))return;
          const present=poly.length>=3 && maskArea(poly,arithmetic)>1e-12;
          const changed=masks.filter(m=>m.owner!==id);
          if(present){
            const idx=changed.findIndex(m=>m.owner>id);
            changed.splice(idx<0?changed.length:idx,0,maskBounds(poly,id));
          }
          if(changed.length<=6 && changed.reduce((sum,m)=>sum+m.length,0)<=layout.contourCapacity)return;
          if(!present)return {run:-1,events:machineEvents};
          const address=union(base,changed,receiver,l,undefined,id).address;
          return {run:store.read(address,0)?store.read(store.read(address+1,0),0):-1,events:machineEvents};
        }finally{[arithmetic,conditioning,machineEvents,interpolantOrders,boundaryOwner]=state;}
      };
    }
    return union(base,masks,receiver,l,report);
  }
  function union(base,masks,receiver,l,report,onlyOwner){
    const terms=[],contours=[];
    const orderedEnds=l.gate && !l.mirror && receiver.nd===1;
    function storeEdge(a,b,first,last,term,sign,owner){
      if(orderedEnds){
        term.interval=[a,b,first,last];terms.push(term);report?.edgeOwners?.push(owner);
        if(conditioning?.contours){
          const runs=conditioning.contours;
          if(!runs.has(owner))runs.set(owner,[]);
          runs.get(owner).push({axis:term[0],interval:term.interval});
        }
        return;
      }
      if(term[0]===term[1] || term[1]===term[2] || term[0]===term[2])return;
      terms.push(term);report?.edgeOwners?.push(owner);
    }
    if(report?.gateOrders)report.gateOrders=gateEdgeOrders(base,masks,shapes);
    // A switch in the exposed edge of a rounded silhouette occurs when
    // its vertex crosses a sphere sector, or the sector end crosses it.
    // Keep only finite supports participating in an exposed intersection.
    const contacts=report?.sphereContacts;
    function contact(axis,other){
      if(!contacts || typeof axis!=='number' || typeof other!=='number')return;
      let sphere=axis,edge=other;
      if(store.read(sphere,0)!==4){sphere=other;edge=axis;}
      if(store.read(sphere,0)!==4 || store.read(edge,0)!==1)return;
      const key=sphere+'/'+edge;if(contacts.has(key))return;
      const point=i=>[0,1,2].map(k=>store.read(store.read(edge,i),k));
      contacts.set(key,{s:shapes[store.read(sphere,1)],sector:store.read(sphere,2),a:point(1),b:point(2)});
    }
    for(let i=0;onlyOwner===undefined && i<base.length;i++){
      const edge=base[(i+1)%base.length].line,start=base[i].line,end=base[(i+2)%base.length].line;
      const a=base[i],b=base[(i+1)%base.length];
      storeEdge(a,b,a,b,[edge,start,end,1],1,-1);
    }
    prepareUnionIntervals(masks,unionFrames,orderedEnds);
    for(const [j,poly] of masks.entries()){
      contours.push(terms.length);
      if(onlyOwner!==undefined && poly.owner!==onlyOwner)continue;
      for(let e=0;e<poly.length;e++){
        const a=poly[e],b=poly[(e+1)%poly.length],left=a.line,right=poly[(e+2)%poly.length].line;
        const incidence=machineEvents && conditioning?.contours?(other,i,a,b,left,right)=>{
          const x=other[i],y=other[(i+1)%other.length];
          const code='i'+poly.owner+'/'+interpolantCorner(store,x)+'/'+interpolantCorner(store,y)+'/';
          const edge={a:x,b:y,interval:true};
          for(const [vertex,h] of [[a,left],[b,right]]){
            machineEvents.set(code+interpolantCorner(store,vertex),{axis:-1,owner:poly.owner,edge,vertex,sign:Number(h>=0)});
          }
        }:undefined;
        const intervals=coveredMaskIntervals(masks,unionFrames,j,a,b,work,orderedEnds,incidence);
        function segment(first,last){
          const start=first===a?left:first[0],stop=last===b?right:last[0];
          if(!orderedEnds && (b.line===start || b.line===stop || start===stop)){
            work.collapsedShadowSegments=(work.collapsedShadowSegments??0)+1;return;
          }
          if(report?.maskContacts)for(const end of [first,last]){
            if(end.owner===undefined || end.owner===poly.owner)continue;
            const rounded=shapes[poly.owner].r<0,body=rounded?poly.owner:end.owner,sheet=rounded?end.owner:poly.owner;
            if(shapes[body].r>=0 || shapes[sheet].r!==0)continue;
            const hullEdge=rounded?b.line:end[0],sheetEdge=rounded?end[0]:b.line;
            if(store.read(hullEdge,0)!==1 || store.read(sheetEdge,0)!==1)continue;
            const key=[body,sheet,hullEdge,sheetEdge].join('/');
            if(!report.maskContacts.has(key))report.maskContacts.set(key,{body,sheet,hullEdge,sheetEdge});
          }
          if(contacts){
            contact(b.line,start);contact(b.line,stop);
            // At either end the neighbouring supports can become exposed
            // on the other side of the current sector.
            if(first!==a){contact(b.line,first[1]);contact(b.line,first[2]);}
            if(last!==b){contact(b.line,last[1]);contact(b.line,last[2]);}
          }
          const endpoints=[first===a?-1:intern([first]),last===b?-1:intern([last]),0,0];
          if(report?.topology)(report.union??=[]).push(b.line+','+start+','+stop);
          storeEdge(a,b,first,last,[b.line,left,right,-2-intern([endpoints])],-1,poly.owner);
        }
        let t=0,from=a;
        for(const iv of intervals.sort((a,b)=>a.lo-b.lo)){
          if(report?.gateOrders && from.owner!==undefined){
            // The union also changes when two overlapping masks exchange
            // the endpoint exposed on a third silhouette. All three finite
            // edges must project to the same point at that exchange.
            for(const end of [iv.first,iv.last]){
              if(end.owner===undefined || end.owner===from.owner || from[0]===end[0] ||
                  b.line===from[0] || b.line===end[0])continue;
              const ids=[b.line,from[0],end[0]].sort((x,y)=>x-y);
              report.gateOrders.set(ids.join('/'),ids);
            }
          }
          if(iv.lo>t){segment(from,iv.first);}
          if(iv.hi>t){t=iv.hi;from=iv.last;}
        }
        if(t<1){segment(from,b);}
      }
    }
    if(report?.topology)report.signature='union/'+(report.union??[]).sort().join('/');
    work.namedUnionPlans=(work.namedUnionPlans??0)+1;
    prepareUnionTerms(store,l,terms);
    return {address:unionSegments(store,terms,work,contours,masks),edges:terms.length};
  }
  return {paths,compile(p,n,id,j,wo,report){
    boundaryOwner=-1;
    arithmetic=paths[j].arithmetic;
    interpolantOrders=report?.interpolantOrders;
    machineEvents=report?.machineEvents;
    conditioning=report?.conditioning;
    const edges=compile(arithmetic===packed?p.map(Math.fround):p,arithmetic===packed?n.map(Math.fround):n,id,paths[j],j,wo,report);
    work.apertureRegions++;
    if(edges.address!==undefined){if(report)report.edges=edges.edges;work.boundaryEdges+=edges.edges;return edges.address;}
    if(report)report.edges=edges.length;
    if(!edges.length)return -1;
    work.boundaryEdges+=edges.length;
    return store.references(edges);
  }};
}
