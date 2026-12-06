// A cone uses dominant-axis direction ratios. For origins in the expanded
// ball and directions in its rectangular cone, interval projection encloses
// every landing on a plane and every earlier segment point. A common finite
// first surface can therefore be returned without a per-ray scene search.
import {directionDirectory} from './visibility-bounds.js';
import {along,dot,minus} from './region-geometry.js';
export function sphereTerminalCones(ball,shapes,boxes=[],previous,setup={}){
  const radius=ball.r+2e-5,low=ball.c.map(x=>x-radius),high=ball.c.map(x=>x+radius);
  const enclosure=boxes.find(({lo,hi})=>{
    const pad=1e-5*(1+Math.hypot(...minus(hi,lo)));
    return low.every((x,k)=>x>lo[k]+pad && high[k]<hi[k]-pad);
  });
  const others=shapes.filter(s=>s!==ball && !enclosure?.lo.some((x,k)=>s.hi[k]<x-1e-4 || s.lo[k]>enclosure.hi[k]+1e-4)),charts=[];
  const key=JSON.stringify([ball.i,ball.c,ball.r,ball.contactLinks,others.map(s=>[s.i,s.lo,s.hi,s.r,
    ...(!s.r?[s.c,s.n,s.v,s.sides,s.contactLinks]:[])])]);
  if(previous?.key===key){setup.reusedSphereTerminalFields=(setup.reusedSphereTerminalFields??0)+1;return previous;}
  setup.sphereTerminalFields=(setup.sphereTerminalFields??0)+1;
  const margin=2e-5*(1+radius+Math.hypot(...ball.c));
  const offset=(s,p)=>dot(s.n,minus(p,s.c));
  const planes=new Map(others.filter(s=>!s.r).map(s=>[s,offset(s,ball.c)]));
  function chart(axis,sign){
    const u=(axis+1)%3,v=(axis+2)%3;
    return directionDirectory(others,low,high,axis,sign,(list,left,right,work)=>{
      work.sphereTerminalConeBuilds=(work.sphereTerminalConeBuilds??0)+1;
      const range=[0,0,0];range[axis]=[sign,sign];range[u]=[left[0],right[0]];range[v]=[left[1],right[1]];
      for(const s of list){
        if(!planes.has(s))continue;
        const height=planes.get(s),extent=radius*Math.hypot(...s.n);
        if(Math.abs(height)<extent-2*margin)continue;
        const side=-Math.sign(height);
        let near=0,far=0;
        for(let k=0;k<3;k++){
          const a=range[k][0]*s.n[k]*side,b=range[k][1]*s.n[k]*side;
          near+=Math.min(a,b);far+=Math.max(a,b);
        }
        if(near<1e-6)continue;
        const t0=Math.max(0,(Math.abs(height)-extent)/far),t1=(Math.abs(height)+extent)/near;
        const end=range.map(([a,b],k)=>[low[k]+Math.min(a*t0,a*t1),high[k]+Math.max(b*t0,b*t1)]);
        function lower(n,origin){
          let min=0;
          for(let k=0;k<3;k++)min+=n[k]*(end[k][Number(n[k]<0)]-origin[k]);
          return min;
        }
        if(s.sides.some((n,i)=>lower(n,s.v[i])<=margin))continue;
        const startLo=end.map(([a],k)=>Math.min(a,low[k])),startHi=end.map(([,b],k)=>Math.max(b,high[k]));
        const guards=[];
        const blocked=list.some(o=>{
          if(o===s || o.lo.some((a,k)=>a>startHi[k]+margin || o.hi[k]<startLo[k]-margin))return false;
          if(planes.has(o)){
            const z=planes.get(o),h=Math.sign(z);
            const gap=Math.abs(z)-radius*Math.hypot(...o.n);
            if(gap>=-2*margin && lower(o.n.map(x=>h*x),o.c)>margin){
              if(gap<=margin)guards.push([o,h]);
              return false;
            }
          }
          return true;
        });
        if(!blocked){work.sphereTerminalCertifiedCones=(work.sphereTerminalCertifiedCones??0)+1;return {s,guards};}
      }
      return null;
    });
  }
  function read(p,d,work={}){
    let axis=Math.abs(d[0])>=Math.abs(d[1])?0:1;
    if(Math.abs(d[2])>Math.abs(d[axis]))axis=2;
    const face=2*axis+Number(d[axis]>0);
    charts[face]??=chart(axis,Math.sign(d[axis]));
    const region=charts[face](d,work);
    work.sphereTerminalConeReads=(work.sphereTerminalConeReads??0)+1;
    if(!region)return;
    const {s,guards}=region;
    const off=minus(p,ball.c);
    if(Math.abs(Math.hypot(...off)-ball.r)>1e-7 || dot(off,d)<0 ||
      ball.contactLinks.some(l=>Math.hypot(...minus(l.q,p))<=4e-7))return;
    if(guards.some(([o,h])=>h*offset(o,p)<=margin))return;
    const slope=dot(s.n,d),t=dot(s.n,minus(s.c,p))/slope;
    if(t<=2e-6)return;
    if(s.contactLinks.length){
      const q=along(p,d,t);
      if(s.contactLinks.some(l=>Math.hypot(...minus(l.q,q))<4e-7))return;
    }
    work.sphereTerminalConeHits=(work.sphereTerminalConeHits??0)+1;
    return {id:s.i,n:s.n,t,face:-1,side:Number(slope>0)};
  }
  return {key,read,candidates:others.length};
}
