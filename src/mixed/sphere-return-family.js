// Positive upper envelope for every late exit, including unresolved room
// feedback. Plane membership and angular separation precede the Fresnel
// weighting. No orbit or receiver samples are needed to construct it.
import {finiteReturnMass} from './angular-return.js';
import {along,dot,minus,reflect,times,unit} from './region-geometry.js';
const norm=v=>Math.hypot(...v);
export function encloseSphereReturns(ball,shapes,medium,air,normal,tilt,cosines,skip,roomMax,envelope,explain=false,apertures){
  if(norm(normal)<1e-12 || !(tilt>=0 && tilt<=Math.PI/2) || !air?.chordSourceMax)return;
  const axis=unit(normal),parts=[],work={targets:0,planeExclusions:0,intervals:0,separations:0};
  const law=(D,r)=>finiteReturnMass(ball.r,ball.mat[3],medium.sigma,D,r,cosines,skip);
  const mass=law(1,1);if(!mass)return;
  const all=mass.unrestricted,cache=new Map(),targets=[],bodies=new Map();
  // The faces of the same scattering medium share one possible first
  // return. A bound on reaching its whole support covers their union.
  for(const s of shapes){
    if(s.kind!==3 || s.r || s.mediumIndex<0){targets.push(s);continue;}
    let body=bodies.get(s.mediumIndex);
    if(!body){body={...s,lo:[...s.lo],hi:[...s.hi],members:[]};targets.push(body);bodies.set(s.mediumIndex,body);}
    body.members.push(s.i);
    for(let k=0;k<3;k++){body.lo[k]=Math.min(body.lo[k],s.lo[k]);body.hi[k]=Math.max(body.hi[k],s.hi[k]);}
  }
  function targetMass(s,C,N){
    work.targets++;
    // The support box intersected with the band of possible orbit planes
    // contains every positive first hit (or every unfolded mirror hit).
    const vertices=Array.from({length:8},(_,i)=>C.map((_,k)=>(i&(1<<k)?s.hi:s.lo)[k]));
    const H=Math.sin(tilt)*Math.max(...vertices.map(v=>norm(minus(v,C))))+2e-6;
    const heights=vertices.map(v=>dot(N,minus(v,C)));
    const points=vertices.filter((_,i)=>Math.abs(heights[i])<=H);
    for(let i=0;i<8;i++)for(let k=0;k<3;k++)if(!(i&(1<<k))){
      const j=i+(1<<k),a=heights[i],b=heights[j];
      for(const h of [-H,H])if((a<h && h<b) || (b<h && h<a))points.push(along(vertices[i],minus(vertices[j],vertices[i]),(h-a)/(b-a)));
    }
    if(!points.length){work.planeExclusions++;return [0,0,0];}
    const lo=C.map((_,k)=>Math.min(...points.map(p=>p[k]))),hi=C.map((_,k)=>Math.max(...points.map(p=>p[k])));
    const mid=along(lo,minus(hi,lo),.5),r=norm(minus(hi,lo))*.5+2e-6,D=norm(minus(mid,C));
    if(D<=ball.r+r)return all;
    const key=D+'/'+r;let m=cache.get(key);
    if(!m){
      m=law(D,r);work.intervals+=m.counts.intervals;work.separations+=m.counts.separations;cache.set(key,m);
    }
    return m.factors;
  }
  // Every possible first receiver is present. Looking through a pane or
  // into a mirror preserves the straight ray in unfolded coordinates.
  // A further interacting interface keeps its complete room bound.
  function continuation(C,N,from,parent,side,reflected){
    const sum=parent.map((v,k)=>v*air.chordSourceMax[k]);
    for(const s of targets){
      if(s===from)continue;
      const n=times(unit(from.n),side);
      if(side && dot(n,n.map((v,k)=>(v>0?s.hi[k]:s.lo[k])-from.c[k])) < -2e-6){
        work.interfaceExclusions=(work.interfaceExclusions??0)+1;continue;
      }
      if(apertures?.excludes(from,s,reflected)){
        work.finiteApertureExclusions=(work.finiteApertureExclusions??0)+1;continue;
      }
      const m=targetMass(s,C,N);
      const narrow=Math.abs(dot(from.n,axis))===0 || Math.abs(dot(from.n,axis))===1;
      const port=envelope?.bound(from,s,narrow);
      for(let k=0;k<3;k++)sum[k]+=Math.min(parent[k],m[k])*(port?.[k]??s.diffuseRoomMax??roomMax);
    }
    return sum.map((v,k)=>Math.min(v,(envelope?.max[k]??roomMax)*parent[k]));
  }
  const upper=all.map((v,k)=>v*air.chordSourceMax[k]);
  const sine=Math.sin(tilt);
  for(const s of targets){
    if(s===ball)continue;
    if(!s.members && apertures?.excludesDonorFamily(s.i,axis,sine,work)){
      work.occludedDonorExclusions=(work.occludedDonorExclusions??0)+1;continue;
    }
    const m=targetMass(s,ball.c,axis);
    if(!m.some(v=>v>0))continue;
    let bound=m.map(v=>v*(s.diffuseRoomMax??roomMax));
    if(!s.r && (s.kind===1 || s.kind===4)){
      const n=unit(s.n),C=along(ball.c,n,-2*dot(n,minus(ball.c,s.c)));
      const h=dot(n,minus(ball.c,s.c)),sign=Math.abs(h)>ball.r+2e-6?Math.sign(h):0;
      const reflection=continuation(C,reflect(axis,n),s,m,sign,true);
      if(s.kind===1)bound=bound.map((v,k)=>Math.min(v,s.mat[k]*reflection[k]));
      else{
        const transmission=continuation(ball.c,axis,s,m,-sign,false);
        const maxD=Math.max(...s.v.map(p=>norm(minus(p,ball.c))))+ball.r+2e-6;
        const lo=Math.max(0,(Math.abs(h)-ball.r-2e-6)/maxD),eta=1/s.mat[3],ct=Math.sqrt(1-eta*eta*(1-lo*lo));
        let R=1;
        if(eta===1)R=0;
        else if(eta>0 && eta<1){
          const amplitude=(a,b,c,d)=>Math.max(Math.abs((a-d)/(a+d)),Math.abs((b-c)/(b+c)))**2;
          const one=.5*(amplitude(eta*lo,eta,ct,1)+amplitude(lo,1,eta*ct,eta));
          R=Math.min(1,2*one/(1+one)+2e-8);
        }
        // Reflection/transmission may vary with the exit, so sum their
        // individual upper bounds, capped by the whole available supply.
        bound=bound.map((v,k)=>Math.min(v,R*reflection[k]+s.mat[k]*transmission[k]));
      }
    }
    if(envelope){
      const surface=envelope.bound(ball,s,true);
      bound=bound.map((x,k)=>Math.min(x,m[k]*surface[k]));
    }
    parts.push({id:s.i,members:s.members,kind:s.kind,mass:m,bound,
      witness:explain && envelope && [1,3,4].includes(s.kind)?envelope.witness(ball,s,2,true):undefined});
    for(let k=0;k<3;k++)upper[k]+=bound[k];
  }
  return {upper:upper.map((v,k)=>Math.min((envelope?.max[k]??roomMax)*all[k],v)*(1+1e-9)),all,parts,work,feedback:envelope && {global:envelope.max,work:envelope.work,flights:envelope.flightWork}};
}
