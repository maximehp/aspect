// A finite convex hull contributes the projection of each front/back edge.
// Its endpoints are vertices of the authored solid. The supporting planes
// of that same solid cannot shorten this edge any further.
import {cross,dot,minus,times} from './region-geometry.js';

export function finiteSourceContours(w,groups,shapes,keys,work){
  if(!w.gate || !groups.some(g=>g.bodyEdges?.size))return;
  const R=w.receiver.v,A=w.anchor.v[0],U=minus(w.anchor.v[1],A),V=minus(w.anchor.v[3],A);
  const N=cross(U,V),area2=dot(N,N),axis=[cross(V,N),cross(N,U)].map(v=>times(v,1/area2));
  const points=new Map(),vertices=[],terms=new Map(),counts={endpointRules:0,maskProofs:0,maskExclusions:0,baseExclusions:0};
  const multiplicity=new Map();
  for(const group of w.convex)for(const id of group)multiplicity.set(id,(multiplicity.get(id)??0)+1);
  function vertex(v){
    const key=v.join(',');
    if(points.has(key))return points.get(key);
    const corners=R.map(p=>{
      const d=minus(v,p),z=dot(N,d),height=dot(N,minus(A,p));
      return [...axis.map(a=>dot(minus(p,A),a)*z+height*dot(d,a)),z];
    });
    // A projective coordinate has no pole on this receiver if its affine
    // denominator has the same strict sign at every vertex.
    const sign=Math.sign(corners[0][2]);
    if(!sign || corners.some(c=>sign*c[2]<1e-5*Math.sqrt(area2)))return;
    const scale=sign*Math.max(...corners.flat().map(Math.abs)),C=corners.map(c=>times(c,1/scale));
    const value={id:vertices.length,corners:C,point:v};
    vertices.push([C[0],minus(C[1],C[0]),minus(C[3],C[0])]);points.set(key,value);return value;
  }
  // For receiver P and physical endpoint E, the plane of an aperture
  // inequality through E has sign l(P).H_E(P). Both factors are affine.
  // Bounding their product with all corner cross-products suffices on
  // the entire rectangle. Unresolved aperture edges stay in the function.
  const endpointSigns=new Map();
  function endpointSign(id,v){
    const key=v.id*w.lines.length+id,old=endpointSigns.get(key);
    if(old!==undefined)return old;
    const l=w.lines[id],e=l.segment;
    let sign=0;
    if(e){
      const u=minus(e.b,e.a),delta=minus(v.point,e.a);
      const normal=times(cross(delta,u),e.sign),z=R.map(p=>dot(normal,minus(p,e.a)));
      const eps=4e-6*Math.hypot(...u)*(1+Math.hypot(...delta))*(1+Math.max(...R.map(p=>Math.hypot(...minus(p,e.a)))));
      sign=Math.min(...z)>eps?1:Math.max(...z)<-eps?-1:0;
    }else if(l.c && l.c.slice(1).every(r=>r.every(x=>x===0))){
      const z=v.corners.map(h=>dot(l.c[0],h));
      sign=Math.min(...z)>1e-5?1:Math.max(...z)<-1e-5?-1:0;
    }
    endpointSigns.set(key,sign);return sign;
  }
  function interior(id,v){
    if(endpointSign(id,v)>0)return true;
    const line=w.lines[id];if(!line.c)return false;
    const L=line.corners??[line.c[0]];
    return L.every(l=>v.corners.every(h=>dot(l,h)>8e-6*(1+l.reduce((s,x,i)=>s+Math.abs(x*h[i]),0))));
  }
  // A nonzero signed volume separates every ray to a finite segment
  // from a candidate blocker. For a fixed coordinate axis it is separately
  // affine in P, endpoint and blocker point. For the plane of the segment
  // itself it is affine in P and blocker point. Extremize on the corners.
  function separate(a,b,body){
    counts.maskProofs++;
    for(const e of [null,U,V]){
      let side=0,ok=true;
      for(const p of R){
        for(const v of e?[a,b]:[a]){
          const n=cross(e??minus(b,a),minus(v,p)),o=e?p:a;
          let lo=0,hi=0,abs=0;
          for(let k=0;k<3;k++){
            const h=n[k]*(body.hi[k]-o[k]),l=n[k]*(body.lo[k]-o[k]);
            lo+=Math.min(l,h);hi+=Math.max(l,h);abs+=Math.max(Math.abs(l),Math.abs(h));
          }
          const eps=1e-5*(1+abs+Math.hypot(...n));
          const s=lo>eps?1:hi< -eps?-1:0;
          if(!s || side && side!==s){ok=false;break;}
          side=s;
        }
        if(!ok)break;
      }
      if(ok)return true;
    }
    return false;
  }
  for(let g=1;g<groups.length;g++){
    const group=groups[g],body=shapes[group.id];if(!body?.authoredHull || !group.bodyEdges)continue;
    const front=Math.min(...body.vertices.map(p=>w.sense*dot(N,minus(p,A))));
    if(R.some(p=>front-w.sense*dot(N,minus(p,A))<=1e-5*Math.sqrt(area2)))continue;
    for(const id of w.convex[g]){
      if(multiplicity.get(id)!==1)continue;
      const edge=group.bodyEdges.get(keys[id]);if(!edge)continue;
      const a=vertex(edge.a),b=vertex(edge.b);if(!a || !b)continue;
      const aperture=w.convex[0].filter(i=>!(interior(i,a) && interior(i,b)));
      counts.baseExclusions+=w.convex[0].length-aperture.length;
      const masks=[];let buried=false;
      for(let h=1;h<groups.length;h++)if(h!==g){
        if(separate(edge.a,edge.b,shapes[groups[h].id])){counts.maskExclusions++;continue;}
        let available;
        if(groups[h].bodyEdges && endpointSigns.size<90000){
          available=[];let miss=false;
          for(const j of w.convex[h]){
            const sa=endpointSign(j,a),sb=endpointSign(j,b);
            if(sa===1 && sb===1)continue;
            if(sa===-1 && sb===-1 && !w.lines[j].guards?.length){miss=true;break;}
            available.push(j);
          }
          if(miss){counts.maskExclusions++;continue;}
          if(!available.length){buried=true;break;}
          if(available.length>8 || available.length>=w.convex[h].length)available=undefined;
        }
        masks.push({group:h,ids:available});
      }
      terms.set(id,{a:a.id,b:b.id,aperture,masks,buried,collar:edge.collar??0});counts.endpointRules++;
    }
  }
  counts.contourEndpointSigns=endpointSigns.size;
  if(terms.size){
    for(const [k,v] of Object.entries(counts))work[k]=(work[k]??0)+v;
    return {vertices,terms,counts};
  }
}

// In a transverse section normal to a common extrusion axis, the sign of
// (A-P) x (B-P) orders two angular intervals. For boxes it suffices to
// test their transverse corners. Each test is an affine half-plane in P.
export function separateExtrusions(w,groups,shapes){
  const R=w.receiver.v,sets=groups.map(()=>[]);
  function profile(s,k){
    const b=s.roundedBody,j=(k+1)%3,l=(k+2)%3;
    return [-1,1].flatMap(a=>[-1,1].map(z=>b.center.map((v,i)=>v+a*b.half[j]*b.axes[j][i]+z*b.half[l]*b.axes[l][i])));
  }
  function clip(poly,g){
    const out=[],f=p=>p[0]*g[0]+p[1]*g[1]+g[2];
    for(const [i,a] of poly.entries()){
      const b=poly[(i+1)%poly.length],lo=f(a),hi=f(b);
      if(lo>=0)out.push(a);
      if((lo<0)!==(hi<0))out.push(a.map((v,k)=>v+(b[k]-v)*lo/(lo-hi)));
    }
    return out;
  }
  const square=[[0,0],[1,0],[1,1],[0,1]];
  for(let i=1;i<groups.length;i++)for(let j=1;j<i;j++){
    const a=shapes[groups[i].id],b=shapes[groups[j].id];
    if(!a?.roundedBody || !b?.roundedBody)continue;
    const major=s=>s.half.indexOf(Math.max(...s.half));
    const ka=major(a.roundedBody),kb=major(b.roundedBody),axis=a.roundedBody.axes[ka];
    if(Math.hypot(...cross(axis,b.roundedBody.axes[kb]))>1e-12)continue;
    const A=profile(a,ka),B=profile(b,kb);
    // A tangent hull of a fillet can extend past the authored box by
    // roundoff. Verify that these transverse boxes contain every vertex.
    const contained=(s,k)=>s.vertices.every(v=>s.roundedBody.axes.every((n,j)=>j===k ||
      Math.abs(dot(n,minus(v,s.c)))<=s.roundedBody.half[j]+2e-6));
    if(!contained(a,ka) || !contained(b,kb))continue;
    for(const sign of [-1,1]){
      const lines=A.flatMap(q=>B.map(z=>{
        const h=R.map(p=>sign*dot(axis,cross(minus(q,p),minus(z,p))));
        const margin=3e-5*(1+Math.max(...R.map(p=>Math.hypot(...minus(q,p))+Math.hypot(...minus(z,p)))));
        return [h[1]-h[0],h[3]-h[0],h[0]-margin];
      }));
      const planes=lines.filter(g=>g[2]+Math.min(0,g[0])+Math.min(0,g[1])<=0);
      const hull=planes.reduce(clip,square);if(hull.length<3)continue;
      // Keep the original signed separating planes. Remove a redundant
      // plane only if it holds on the entire domain defined by the rest.
      for(let k=planes.length-1;k>=0;k--){
        const others=planes.filter((_,i)=>i!==k),g=planes[k],poly=others.reduce(clip,square);
        if(poly.every(p=>dot(g,[...p,1])>1e-7))planes.splice(k,1);
      }
      sets[i].push({other:j,planes});sets[j].push({other:i,planes});
    }
  }
  return sets;
}

// A rounded hull changes its projected contour only on an incident face
// plane. Select its finite contour once at a physical receiver position.
// Each leaf keeps every support that could cut the aperture in that domain.
export function contourStates(w,ids,stats){
  if(!w.finite || ids.length<16 || ids.some(i=>!w.lines[i].c))return;
  const tests=new Map(),value=(g,p)=>g[0]*p[0]+g[1]*p[1]+g[2];
  for(const id of ids)for(const g of w.lines[id].guards??[]){
    const sign=Math.sign(g.find(x=>x!==0)??1),key=g.map(v=>v*sign).join('/');
    if(!tests.has(key))tests.set(key,g.map(v=>v*sign));
  }
  if(!tests.size)return;
  const slack=g=>4e-6*(1+g.reduce((a,b)=>a+Math.abs(b),0));
  const polygon=[[-1e-5,-1e-5],[1.00001,-1e-5],[1.00001,1.00001],[-1e-5,1.00001]];
  const front=(poly,g,sign,eps)=>{
    const out=[];
    for(const [i,a] of poly.entries()){
      const b=poly[(i+1)%poly.length],x=sign*value(g,a)-eps,y=sign*value(g,b)-eps;
      if(x>=0)out.push(a);
      if((x<0)!==(y<0))out.push(a.map((v,k)=>v+(b[k]-v)*x/(x-y)));
    }
    return out;
  };
  let nodes=0;
  function build(poly,candidates,guards){
    nodes++;
    const selected=[];
    for(const id of candidates){
      const l=w.lines[id];
      if(l.guards?.some(g=>poly.every(p=>value(g,p)<-slack(g))))continue;
      const alwaysOn=!l.guards?.some(g=>poly.some(p=>value(g,p)<=slack(g)));
      let inside=true,excluded=true;
      for(const p of poly){
        const c=l.c[0].map((v,k)=>v+p[0]*l.c[1][k]+p[1]*l.c[2][k]);
        inside &&= c[2]+Math.min(0,c[0])+Math.min(0,c[1])>1e-5;
        excluded &&= c[2]+Math.max(0,c[0])+Math.max(0,c[1])< -1e-5;
      }
      if(alwaysOn && excluded)return {outside:true};
      if(!inside)selected.push(id);
    }
    let score=0,split;
    if(nodes<47 && selected.length>8)for(const g of guards){
      const z=poly.map(p=>value(g,p)),l=Math.min(...z),h=Math.max(...z),s=slack(g);
      if(l>=-2*s || h<=2*s)continue;
      const merit=Math.min(h,-l)/(h-l);
      if(merit>score){score=merit;split=g;}
    }
    if(!split)return {ids:selected};
    const eps=slack(split)*3,rest=guards.filter(g=>g!==split);
    // The shader retains the original list in the roundoff collar.
    return {g:split,eps,positive:build(front(poly,split,1,eps*.6),selected,rest),
      negative:build(front(poly,split,-1,eps*.6),selected,rest)};
  }
  const tree=build(polygon,ids,[...tests.values()]);
  stats.contourStates=(stats.contourStates??0)+nodes;
  return tree;
}
