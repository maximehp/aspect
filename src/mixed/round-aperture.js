// Angular shadow of the Minkowski sum of an orthogonal box and a ball.
// Each exposed core edge contributes a tangent plane. At a core vertex
// the limb between two such planes is a small circle. Its chord accepts
// the interior of the adjoining straight silhouette. Beyond the chord
// the exact condition is membership in the disk about that vertex.
import {along,cross,dot,minus,times,unit} from './region-geometry.js';
import {pencilEnvelope,outsideEnvelope} from './pencil-envelope.js';
const len=v=>Math.hypot(...v),point=(s,u,v)=>along(along(s.v[0],minus(s.v[1],s.v[0]),u),minus(s.v[3],s.v[0]),v);
const bits=(i,k)=>i&(1<<k)?1:-1;
const corners=(lo,hi)=>Array.from({length:8},(_,i)=>lo.map((x,k)=>bits(i,k)>0?hi[k]:x));
const span=(lo,hi)=>lo<0 && hi>0?0:Math.min(Math.abs(lo),Math.abs(hi));
const ticks=(w,k,n=1)=>{if(w)w[k]=(w[k]??0)+n;};
const xy=[[0,0],[1,0],[1,1],[0,1]];
function tangent(E,p){
  const q=minus(p,E.c),v=along(q,E.axis,-dot(q,E.axis)),D=len(v),a=E.r/D,b=Math.sqrt(1-a*a);
  return times(along(times(v,a),cross(E.axis,v),E.sign*b),1/D);
}
function roundBody(s,P,stats){
  ticks(stats,'roundBodyTrials');
  const {axes,half,radius:r,center}=s.roundedBody,core=half.map(x=>x-r);
  if(!(r>0 && core.every(x=>x>0)) || !axes.every((u,i)=>axes.every((v,j)=>Math.abs(dot(u,v)-Number(i===j))<2e-12)))return;
  const h=axes.map(n=>P.map(p=>dot(n,minus(p,center)))),mid=times(P.reduce((a,p)=>along(a,p,1),[0,0,0]),1/P.length);
  // Tangent ownership can switch on an offset face plane, or when
  // the eye enters the infinite cylinder. Exclude both events on P.
  for(const [j,d] of h.entries())for(const sign of [-1,1]){
    const range=d.map(x=>x-sign*half[j]);if(Math.min(...range)<=1e-6 && Math.max(...range)>=-1e-6)return;
  }
  const edges=[],vertices=Array.from({length:8},(_,i)=>axes.reduce((q,n,k)=>along(q,n,bits(i,k)*core[k]),center));
  const arcs=vertices.map(()=>[]);
  for(let i=0;i<8;i++)for(let k=0;k<3;k++)if(bits(i,k)<0){
    const j=(k+1)%3,l=(k+2)%3,dist=a=>span(Math.min(...h[a])-bits(i,a)*core[a],Math.max(...h[a])-bits(i,a)*core[a]);
    if(Math.hypot(dist(j),dist(l))<=r+1e-6)return;
    for(const sign of [-1,1]){
      ticks(stats,'roundTangentProofSolves');
      const e={c:vertices[i],axis:axes[k],r,sign},m=tangent(e,mid);
      if(dot(m,axes[j])*bits(i,j)<=0 || dot(m,axes[l])*bits(i,l)<=0)continue;
      arcs[i].push(edges.length);arcs[i+(1<<k)].push(edges.length);edges.push(e);
    }
  }
  if(!edges.length || arcs.some(a=>a.length && a.length!==2))return;
  const caps=[];
  for(const [i,pair] of arcs.entries())if(pair.length){
    const floor=Math.hypot(...h.map((values,k)=>span(Math.min(...values)-bits(i,k)*core[k],Math.max(...values)-bits(i,k)*core[k])));
    // Normals in one octant have nonnegative pairwise dot products.
    // For r/D < 1/2 only the short small-circle arc can lie in it.
    if(floor<=2*r+1e-6)return;
    caps.push({c:vertices[i],r,pair});
  }
  return {id:s.i,edges,caps};
}
function normalPlane(p,a,b,inside){
  const m=unit(cross(minus(a,p),minus(b,a)));
  return times(m,Math.sign(dot(m,minus(inside,p))));
}
// The stored instruction stream is also the GPU input. World geometry
// and optical source values remain separate. Each clause is plane OR
// disk, with single planes and isolated balls as the limiting cases.
// A slice of a convex pencil is inside the coordinate bounds of its
// surviving vertices and its edges cut by the two slab planes. All
// pairs include every hull edge. A separation on any axis suffices.
function outsideSlice(s,points,stats){
  ticks(stats,'roundSliceTrials');
  for(let k=0;k<3;k++){
    const a=s.lo[k]-1e-7,b=s.hi[k]+1e-7;
    const clipped=points.filter(p=>p[k]>=a && p[k]<=b);
    for(const h of [a,b])for(const p of points)if(p[k]<h)for(const q of points)if(q[k]>h){
      ticks(stats,'roundSlabCrossings');clipped.push(along(p,minus(q,p),(h-p[k])/(q[k]-p[k])));
    }
    if(!clipped.length || [0,1,2].some(j=>clipped.every(p=>p[j]<s.lo[j]-1e-7) ||
      clipped.every(p=>p[j]>s.hi[j]+1e-7)))return true;
  }
  return false;
}
function program(P,n,lamp,gate,shapes,receiver,stats){
  const hull=pencilEnvelope([...P,...lamp.v]),groups=[],hp=(p,s)=>dot(s.n,minus(p,s.c));
  const R=P.map(p=>hp(p,gate)),L=lamp.v.map(p=>hp(p,gate));
  if(!(Math.min(...R)>1e-7 && Math.max(...L)<-1e-7 || Math.max(...R)<-1e-7 && Math.min(...L)>1e-7))return;
  const rect=s=>({id:s.i,v:s.v,c:s.c});
  for(const s of shapes){
    if(s.i===receiver.i || s.i===gate.i || s.i===lamp.i)continue;
    ticks(stats,'pencilShapeTests');
    if(outsideEnvelope(s,hull) || outsideSlice(s,[...P,...lamp.v],stats))continue;
    if(!s.r && s.v.every(p=>hp(p,receiver)===0))continue;
    // A coplanar wall beside the open pane cannot occult its interior.
    if(!s.r && s.v.every(p=>hp(p,gate)===0) &&
      gate.sides.some((f,i)=>s.v.every(p=>dot(f,minus(p,gate.v[i]))<=0)))continue;
    if(!s.r){
      const a=P.map(p=>hp(p,s)),b=lamp.v.map(p=>hp(p,s));
      if(Math.min(...a,...b)>1e-7 || Math.max(...a,...b)<-1e-7)continue;
    }
    // Only geometry strictly in front of the light can interrupt a
    // positive incident direction before it reaches the finite source.
    const V=s.r?corners(s.lo,s.hi):s.v,z=V.map(p=>hp(p,lamp));
    if(Math.max(...z)<-1e-7)continue;
    if(Math.min(...z)<=1e-7)return;
    if(s.roundedBody){
      const body=roundBody(s,P,stats);if(!body)return;
      groups.push(body);
    }else if(s.r>0){
      const near=Math.hypot(...s.c.map((v,k)=>span(Math.min(...P.map(p=>p[k]))-v,Math.max(...P.map(p=>p[k]))-v)));
      if(near<=s.r*(1+2e-6)+1e-6)return;
      groups.push({id:s.i,ball:s.c,r:s.r});
    }else if(!s.r){
      const h=P.map(p=>hp(p,s)),q=lamp.v.map(p=>hp(p,s));
      if(Math.min(...h)>1e-7 && Math.min(...q)>1e-7 || Math.max(...h)<-1e-7 && Math.max(...q)<-1e-7)continue;
      if(!(Math.min(...h)>1e-7 && Math.max(...q)<-1e-7 || Math.max(...h)<-1e-7 && Math.min(...q)>1e-7))return;
      if(s.v.length!==4)return;
      groups.push(rect(s));
    }else return;
  }
  if(!groups.some(g=>g.edges))return;
  // A fixed shader scratch bound, proven before installing the program.
  // A failed capacity test leaves the existing material route available.
  const operands=8+groups.reduce((sum,g)=>sum+(g.edges?g.edges.length+2*g.caps.length:g.ball?1:4),0);
  if(operands>64){ticks(stats,'roundCapacityDeclines');return;}
  return {lamp:rect(lamp),gate:rect(gate),n,groups};
}
export function prepareRoundAperture(receiver,n,lamp,gate,shapes,stats={}){
  if(!gate || gate.v?.length!==4 || receiver.v?.length!==4 || lamp.v?.length!==4 || receiver.kind!==0 || receiver.nd!==1 || receiver.r || lamp.r)return;
  const P=receiver.v,V=lamp.v,R=lamp.c,sourceRadius=Math.max(...V.map(p=>len(minus(p,R))));
  if(P.some(p=>dot(lamp.n,minus(p,R))<10*sourceRadius) || V.some(q=>P.some(p=>dot(n,minus(q,p))<=1e-7)))return;
  const u=minus(P[1],P[0]),v=minus(P[3],P[0]),uu=dot(u,u),vv=dot(v,v);
  if(!(uu>0 && vv>0) || Math.abs(dot(u,v))>1e-13*Math.sqrt(uu*vv) || len(minus(along(P[1],v,1),P[2]))>1e-10)return;
  const chart=p=>[dot(minus(p,P[0]),u)/uu,dot(minus(p,P[0]),v)/vv];
  const magnitude=Math.max(1,...P.flat().map(Math.abs));
  const chartError=[uu,vv].map(t=>16*2**-23*(1+magnitude/Math.sqrt(t)));
  const boxes=new Map(),key=b=>b.join(',');
  function project(lo,hi){
    ticks(stats,'roundProjectionTrials');const pts=[];
    for(const a of V)for(const b of corners(lo,hi)){
      ticks(stats,'roundProjectedCorners');
      const delta=minus(b,a),den=dot(n,delta),t=dot(n,minus(P[0],a))/den;
      if(!(t>=1 && Number.isFinite(t)))return;
      pts.push(chart(along(a,delta,t)));
    }
    const low=[0,1].map(i=>Math.max(0,Math.min(...pts.map(p=>p[i]))-2e-6));
    const high=[0,1].map(i=>Math.min(1,Math.max(...pts.map(p=>p[i]))+2e-6));
    if(low.some((x,k)=>x>=high[k]))return;
    const b=[...low,...high];boxes.set(key(b),b);
  }
  for(const s of shapes)if(s.roundedBody){
    const {axes,half,radius:r,center}=s.roundedBody;
    const core=Array.from({length:8},(_,i)=>axes.reduce((q,a,k)=>along(q,a,bits(i,k)*(half[k]-r)),center));
    // Propose domains from the whole solid, longitudinal edges, and
    // physical end caps. These boxes only select a proven expression.
    project(s.lo,s.hi);
    for(const [i,a] of core.entries()){
      project(a.map(x=>x-r),a.map(x=>x+r));
      for(let k=0;k<3;k++)if(bits(i,k)<0){
        const b=core[i+(1<<k)];project(a.map((x,k)=>Math.min(x,b[k])-r),a.map((x,k)=>Math.max(x,b[k])+r));
      }
    }
  }
  const patches=[],programs=[],index=new Map();
  for(const box of [...boxes.values()].sort((a,b)=>(b[2]-b[0])*(b[3]-b[1])-(a[2]-a[0])*(a[3]-a[1]))){
    if(patches.some(t=>[0,1].every(i=>t.box[i]<=box[i] && t.box[i+2]>=box[i+2])))continue;
    // Float32 vertex and chart arithmetic can select either side of a
    // stored box edge. Prove its function over that collar as well.
    const P=xy.map(([i,j])=>point(receiver,box[2*i]+(2*i-1)*chartError[0],box[2*j+1]+(2*j-1)*chartError[1]));
    ticks(stats,'roundDomainProposals');
    const field=program(P,n,lamp,gate,shapes,receiver,stats);if(!field)continue;
    const signature=JSON.stringify(field.groups);
    let id=index.get(signature);
    if(id===undefined){id=programs.length;index.set(signature,id);programs.push(field);}
    patches.push({box,id});
  }
  if(!patches.length)return;
  ticks(stats,'roundDomains',patches.length);ticks(stats,'roundPrograms',programs.length);
  return {programs,patches,chart};
}
const plane=m=>({m,h:0,s:1}),ball=(p,c,r)=>{
  const d=minus(c,p),D=len(d),s=r/D;return {m:times(d,1/D),s,h:Math.sqrt(1-s*s)};
};
const side=(c,d)=>c.h?(c.s*c.s/(1+c.h)-.5*dot(minus(d,c.m),minus(d,c.m))):dot(c.m,d);
const TAU=2*Math.PI;
// The receiver sees four original source arcs and at most one cut arc.
function cutFraction(dirs,n,m,work){
  ticks(work,'singlePlaneReads');
  const h=dirs.map(d=>dot(m,d)),origin=dirs.find((_,i)=>h[i]<0);
  if(!origin)return 0;
  let enter=origin,leave=origin,sum=0;
  function arc(a,b){
    const delta=minus(b,a),k=cross(a,delta),sin=len(k),cos=dot(a,b);
    const factor=sin<.01 && cos>0?sin*sin*(1/6+3*sin*sin/40):Math.atan2(sin,cos)/(sin||1)-1;
    ticks(work,'cutArcs');return dot(n,along(cross(minus(a,origin),delta),k,factor));
  }
  for(let i=0;i<4;i++){
    const j=(i+1)%4,lit=h[i]<0,next=h[j]<0;let a=dirs[i],b=dirs[j];
    if(lit!==next){
      const hit=unit(along(a,minus(b,a),h[i]/(h[i]-h[j])));
      if(lit){leave=b=hit;}else{enter=a=hit;}
    }
    if(lit || next)sum+=arc(a,b);
  }
  const orientation=Math.sign(dot(cross(minus(dirs[1],dirs[0]),minus(dirs[3],dirs[0])),dirs[0]));
  return Math.max(0,orientation*(sum+arc(leave,enter))/(2*Math.PI));
}
export function roundFraction(field,p,work){
  const F=field,dirs=F.lamp.v.map(q=>unit(minus(q,p))),pole=unit(minus(F.lamp.c,p)),extent=Math.max(...dirs.map(d=>len(minus(d,pole))));
  const circles=[],groups=[];
  function status(c){
    if(c.h){
      const r=c.s*Math.sqrt(2/(1+c.h)),d=len(minus(pole,c.m));
      return d+extent<r-1e-12?1:d-extent>r+1e-12?-1:0;
    }
    const h=dirs.map(d=>dot(c.m,d));return Math.min(...h)>1e-12?1:Math.max(...h)<-1e-12?-1:0;
  }
  const rect=(s,all=false)=>s.v.map((a,i)=>[plane(normalPlane(p,a,s.v[(i+1)%4],s.c)),all]);
  function group(clauses,source=false){
    const rows=[],start=circles.length;
    for(const [a,b] of clauses){
      const sa=b===true?0:status(a),sb=b && b!==true?status(b):-1;
      if(sa===1 || sb===1)continue;
      if(sa<0 && sb<0){circles.length=start;return source?0:1;}
      const pair=[];for(const c of [sa===0 && a,sb===0 && b])if(c){
        let i=circles.findIndex(v=>v.h===c.h && v.s===c.s && v.m.every((x,k)=>x===c.m[k]));
        if(i<0 && !c.h){const j=circles.findIndex(v=>!v.h && v.m.every((x,k)=>x===-c.m[k]));if(j>=0)i=64+j;}
        if(i<0){i=circles.length;circles.push(c);}pair.push(i);
      }
      rows.push(pair);
    }
    if(!source && !rows.length)return 0;
    groups.push(rows);return 1;
  }
  if(!group([...rect(F.lamp,true),...rect(F.gate)],true))return 0;
  for(const g of F.groups){
    let terms;
    if(g.v)terms=rect(g);
    else if(g.ball)terms=[[ball(p,g.ball,g.r)]];
    else{
      const m=g.edges.map(e=>tangent(e,p));ticks(work,'tangentNormals',m.length);
      terms=m.map(n=>[plane(times(n,-1))]);
      for(const cap of g.caps){
        const c=ball(p,cap.c,cap.r),[a,b]=cap.pair.map(i=>times(along(m[i],c.m,c.s),1/c.h));
        const mid=unit(along(a,b,1)),chord=plane(unit(along(times(c.m,c.s*dot(a,mid)),mid,-c.h)));
        terms.push([chord,c]);
      }
    }
    if(!group(terms))return 0;
  }
  ticks(work,'activeCircles',circles.length);ticks(work,'activeGroups',groups.length);
  if(groups.length===2 && groups[0].length===4 && groups[1].length===1 && groups[1][0].length===1){
    const j=groups[1][0][0],c=circles[j%64];
    if(!c.h)return cutFraction(dirs,F.n,times(c.m,j>=64?-1:1),work);
  }
  const lit=(d,i,inside)=>groups.every((g,k)=>g.every(row=>row.some(j=>((j%64===i?inside:side(circles[j%64],d)>=0)!==(j>=64))))===(k===0));
  let sum=0;
  for(const [i,c] of circles.entries()){
    const reference=len(cross(c.m,pole))>1e-12?pole:Math.abs(c.m[0])<.7?[1,0,0]:[0,1,0];
    const b=unit(cross(c.m,reference)),a=cross(b,c.m),events=[-Math.PI,Math.PI];
    for(const [j,t] of circles.entries())if(j!==i){
      const x=c.s*dot(t.m,a),y=c.s*dot(t.m,b),d=Math.hypot(x,y);
      const z=t.h && c.h?(t.s*t.s/(1+t.h)-c.s*c.s/(1+c.h)-c.h*.5*dot(minus(c.m,t.m),minus(c.m,t.m))):
        dot(t.m,c.m)*c.h-t.h;
      if(d<=Math.abs(z))continue;
      const mid=Math.atan2(y,x),arc=Math.acos(-z/d);ticks(work,'circleRoots',2);
      for(let h of [mid-arc,mid+arc]){if(h>Math.PI)h-=TAU;if(h< -Math.PI)h+=TAU;events.push(h);}
    }
    events.sort((a,b)=>a-b);
    const direction=t=>along(along(times(c.m,c.h),a,c.s*Math.cos(t)),b,c.s*Math.sin(t));
    for(let k=1;k<events.length;k++){
      const l=events[k-1],h=events[k];if(h<=l)continue;
      const d=direction((l+h)/2),sign=Number(lit(d,i,true))-Number(lit(d,i,false));
      if(!sign)continue;
      const A=direction(l),B=direction(h),angle=h-l;
      const seg=angle<.02?angle**3*(1/6-angle*angle/120):angle-Math.sin(angle);
      sum+=sign*dot(F.n,along(cross(minus(A,pole),minus(B,A)),c.m,c.s*c.s*seg));ticks(work,'boundaryAntiderivatives');if(c.h)ticks(work,'smallCircleArcs');
    }
  }
  return Math.max(0,sum/(2*Math.PI));
}

// Adapt the physical registrar's geometry once. Surface chart normals,
// rounded-box frames, and bounds all come from the same geometry revision.
export function physicalApertureShapes(g){
  return g.shapes.map(s=>({
    i:s.index,c:s.center,v:s.vertices,n:s.n,sides:s.sides,lo:s.bounds?.min??s.center.map((v,k)=>s.vertices?Math.min(...s.vertices.map(p=>p[k])):v-s.radius),
    hi:s.bounds?.max??s.center.map((v,k)=>s.vertices?Math.max(...s.vertices.map(p=>p[k])):v+s.radius),
    kind:s.m.kind==='diffuse'?0:-1,nd:1,r:s.fillet?-s.fillet:s.radius??0,
    roundedBody:s.fillet?{center:s.center,axes:s.axes,half:s.halfSize,radius:s.fillet}:undefined
  }));
}
export function roundProgramAt(field,p,work){
  if(!field)return;
  const uv=field.chart(p);
  for(const {box,id} of field.patches){
    ticks(work,'patchTests');
    if(uv[0]>=box[0] && uv[1]>=box[1] && uv[0]<=box[2] && uv[1]<=box[3])return field.programs[id];
  }
}

export function packRoundAperture(field,rows){
  const start=rows.length,{patches,programs}=field;
  rows.push([patches.length,programs[0].lamp.id,programs[0].gate.id,0]);
  for(const {box} of patches)rows.push(box,[0,0,0,0]);
  const offsets=programs.map(({groups})=>{
    const at=rows.length;
    rows.push([groups.length,0,0,0]);
    for(const g of groups){
      rows.push([g.v?0:g.ball?1:2,g.id,g.edges?.length??0,g.caps?.length??0]);
      for(const e of g.edges??[])rows.push([...e.c,e.r],[...e.axis,e.sign]);
      for(const cap of g.caps??[])rows.push([...cap.c,cap.r],[...cap.pair,0,0]);
    }
    return at-start;
  });
  patches.forEach(({id},i)=>{rows[start+2+2*i][0]=offsets[id];});
  return start;
}
