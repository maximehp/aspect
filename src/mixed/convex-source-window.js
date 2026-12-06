// A finite-source boundary is the exposed part of the aperture edges minus
// the exposed portions of each convex shadow boundary. Each convex footprint
// shares its inequalities between all edges. No root search or polygon mesh
// is needed to evaluate this signed angular area.
import {finiteSourceContours,separateExtrusions,contourStates} from './finite-source-contours.js';
import {along,cross,dot,minus,times,unit} from './region-geometry.js';
export function strictConvexSheet(s){
  const turns=s.v.map((p,i,v)=>dot(s.n,cross(minus(v[(i+1)%v.length],p),minus(p,v[(i+v.length-1)%v.length]))));
  return turns.every(v=>v>0) || turns.every(v=>v<0);
}
export function convexSourceWindow(lines,groups,receiver,n,lamp,gate,anchor,sense,work,shapes){
  const constraints=groups.map(g=>[...new Set(g.ids)]);
  const keys=[...new Set(constraints.flat())],index=new Map(keys.map((key,i)=>[key,i]));
  const lists=constraints.map(ids=>ids.map(key=>index.get(key)));
  const entries=lists.reduce((n,list)=>n+list.length,0);
  if(keys.length>65535 || entries>4096 || lists.length>80){
    work.windowDecline='convex window capacity '+keys.length+'/'+entries+'/'+lists.length;return;
  }
  work.convexSupportOperands=(work.convexSupportOperands??0)+keys.length;
  work.convexGroups=(work.convexGroups??0)+lists.length;
  work.convexConstraintIds=(work.convexConstraintIds??0)+entries;
  // In the plane of a facet of a convex sight cone, the two neighbouring
  // facets bound its entire wedge. Every other facet's halfspace contains
  // that wedge. This also applies to the registered polygonal sphere cone.
  const cycles=lists.map((ids,g)=>groups[g].cyclic && ids.length===groups[g].ids.length &&
    ids.length>=3 && ids.every((id,k)=>id===ids[0]+k)?ids[0]:-1);
  const window={receiver,n,lamp,gate,anchor,sense,extended:true,cycles,lines:keys.map(k=>lines[k]),convex:lists,
    edges:lists,blockers:groups.slice(1).map(g=>g.id)};
  if(shapes){
    window.finite=finiteSourceContours(window,groups,shapes,keys,work);
    if(window.finite){
      window.separations=separateExtrusions(window,groups,shapes);
      window.states=window.convex.map(ids=>contourStates(window,ids,work));
    }
  }
  return window;
}
export function sphereMaskLines(ball,p,anchor){
  const off=minus(ball.c,p),len=Math.hypot(...off),z=unit(off);
  const x=unit(cross(Math.abs(z[1])<.8?[0,1,0]:[1,0,0],z)),y=cross(z,x);
  const axes=[minus(anchor.v[1],anchor.v[0]),minus(anchor.v[3],anchor.v[0]),minus(anchor.v[0],p)];
  const sin=Math.min(1,ball.r/len),cos=Math.sqrt(Math.max(0,1-sin*sin));
  return Array.from({length:24},(_,j)=>{
    if(len<ball.r-2e-14*Math.max(1,ball.r))return [0,0,1];
    if(cos===0 && j)return [0,0,1];
    const a=(j+.5)*Math.PI/12,rad=along(times(x,Math.cos(a)),y,Math.sin(a));
    const normal=along(times(z,sin*Math.cos(Math.PI/24)),rad,-cos),line=axes.map(e=>dot(normal,e));
    const scale=Math.max(1e-20,...line.map(Math.abs));return times(line,1/scale);
  });
}
export function convexWindowFraction(w,p,work={}){
  const axes=[1,3].map(i=>minus(w.receiver.v[i],w.receiver.v[0]));
  const uv=axes.map(e=>dot(minus(p,w.receiver.v[0]),e)/dot(e,e)),sphere=new Map();
  const origin=minus(w.anchor.v[0],p),su=minus(w.anchor.v[1],w.anchor.v[0]),sv=minus(w.anchor.v[3],w.anchor.v[0]);
  let normal=w.n;
  if(w.curved){
    const s=w.receiver,o=minus(p,s.c),local=s.v.slice(0,3).map(a=>dot(o,a));
    normal=unit(s.v.slice(0,3).reduce((sum,a,k)=>along(sum,a,Math.sign(local[k])*Math.max(0,Math.abs(local[k])-s.half[k]-s.r)),[0,0,0]));
  }
  const line=w.lines.map(({c,guards,ball,arc,horizon,worldEdge,sheetGuard})=>{
    const plane=l=>dot(l,p)+l[3];
    if(sheetGuard)return [0,0,plane(sheetGuard)>1e-11?1:-1];
    if(horizon || worldEdge){
      if(worldEdge?.guards.some(l=>plane(l)<0))return [0,0,1];
      const n=horizon?normal:times(cross(worldEdge.e,minus(p,worldEdge.a)),worldEdge.sign);
      const vals=[dot(n,su),dot(n,sv),dot(n,horizon?origin:minus(w.anchor.v[0],worldEdge.a))];
      return times(vals,1/Math.max(1e-20,...vals.map(Math.abs)));
    }
    if(ball){if(!sphere.has(ball))sphere.set(ball,sphereMaskLines(ball,p,w.anchor));return sphere.get(ball)[arc];}
    if(guards?.some(([a,b,k])=>a*uv[0]+b*uv[1]+k<0))return [0,0,1];
    return along(along(c[0],c[1],uv[0]),c[2],uv[1]);
  });
  const groups=w.convex.map(ids=>{
    const out=[];
    for(const id of ids){
      const [a,b,c]=line[id];
      if(c+Math.max(0,a)+Math.max(0,b)< -1e-10)return null;
      if(c+Math.min(0,a)+Math.min(0,b)<=1e-10)out.push(id);
    }
    return out;
  });
  if(!groups[0] || groups.slice(1).some(g=>g?.length===0))return 0;
  const base=minus(w.anchor.v[0],p),u=minus(w.anchor.v[1],w.anchor.v[0]),v=minus(w.anchor.v[3],w.anchor.v[0]);
  const pole=unit(minus(w.anchor.c,p));let result=0;
  for(const [g,ids] of groups.entries())for(const id of ids??[]){
    const [a,b,c]=line[id],m=Math.max(Math.abs(a),Math.abs(b));if(m<1e-12)continue;
    const o=Math.abs(a)>Math.abs(b)?[-c/a,0]:[0,-c/b],d=[b/m,-a/m];
    function cut(range,idx,own){
      for(const j of groups[idx]){
        if(j===id && own)continue;
        work.intervalTests=(work.intervalTests??0)+1;
        const [x,y,z]=line[j],k=x*d[0]+y*d[1],f=z+x*o[0]+y*o[1];
        if(Math.abs(k)<1e-12){
          const same=a*x+b*y>0;
          const keep=own?same && !(idx===0 && g!==0 || j<id):g===0?same:!same || idx<g;
          if(f< -1e-12 || Math.abs(f)<=1e-12 && !keep)return false;
        }else if(k>0)range[0]=Math.max(range[0],-f/k);else range[1]=Math.min(range[1],-f/k);
        if(range[0]>=range[1])return false;
      }
      return true;
    }
    const r=[-1,1];if(!cut(r,0,true) || g!==0 && !cut(r,g,true))continue;
    if(g!==0 && groups[0].includes(id))continue;
    const holes=[];
    for(let i=1;i<groups.length;i++)if(groups[i] && i!==g){
      const h=r.slice();if(cut(h,i,false))holes.push(h);
    }
    const root=along(along(base,u,o[0]),v,o[1]),slope=along(times(u,d[0]),v,d[1]);
    function arc(l,h){
      if(h<=l)return;
      const x=unit(along(root,slope,l)),y=unit(along(root,slope,h)),dy=minus(y,x),cr=cross(x,dy);
      const sn=Math.hypot(...cr),cs=dot(x,y),f=cs>0 && sn<.01?sn*sn*(1/6+3*sn*sn/40):Math.atan2(sn,cs)/(sn||1)-1;
      result+=(g?-1:1)*dot(normal,along(cross(minus(x,pole),dy),cr,f));
      work.visibleSegments=(work.visibleSegments??0)+1;
    }
    let cursor=r[0];for(const [l,h] of holes.sort((a,b)=>a[0]-b[0])){arc(cursor,l);cursor=Math.max(cursor,h);}
    arc(cursor,r[1]);
  }
  return Math.max(0,w.sense*result/(2*Math.PI));
}
