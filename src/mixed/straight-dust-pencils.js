// Unfold a sequence of specular sheets and thin panes. In the final virtual
// camera every point of a donor face projects by an ordinary perspective
// division. The finite gates restrict the film domain at each crossing.
import {dot,minus,plus,along,unit,times,reflect} from './region-geometry.js';

function clip(poly,dist){
  const out=[];
  for(let k=0;k<poly.length;k++){
    const a=poly[k],b=poly[(k+1)%poly.length],u=dist(a),v=dist(b);
    if(u>=0)out.push(a);
    if(u*v<0)out.push(along(a,minus(b,a),u/(u-v)));
  }
  return out;
}
function coverage(poly,view,vertices){
  const ahead=clip(vertices,q=>dot(minus(q,view.p),view.d)-1e-7);
  if(ahead.length<3)return [];
  const rr=dot(view.r,view.r),vv=dot(view.v,view.v),pts=ahead.map(q=>{
    const ray=minus(q,view.p),z=dot(ray,view.d);return [dot(ray,view.r)/rr/z,dot(ray,view.v)/vv/z];
  });
  const area=pts.reduce((s,p,k)=>{const q=pts[(k+1)%pts.length];return s+p[0]*q[1]-p[1]*q[0];},0);
  for(let i=0;i<pts.length && poly.length;i++){
    const a=pts[i],b=pts[(i+1)%pts.length],x=b[0]-a[0],y=b[1]-a[1],pad=3e-7*Math.hypot(x,y);
    poly=clip(poly,q=>Math.sign(area)*(x*(q[1]-a[1])-y*(q[0]-a[0]))+pad);
  }
  return poly;
}
export function straightDustPencil(basis,steps,work){
  let view=basis,gate,domain=[[-1,-1],[1,-1],[1,1],[-1,1]];
  for(const [s,branch] of steps){
    if(s.r || (s.kind!==1 && s.kind!==4) || (s.kind===1 && branch!==0))return null;
    domain=coverage(domain,view,s.v);gate=s;
    if(branch===0){
      view={p:plus(s.c,reflect(minus(view.p,s.c),s.n)),d:reflect(view.d,s.n),
        r:reflect(view.r,s.n),v:reflect(view.v,s.n)};
    }
    work.glassPathReconstructions++;
  }
  const rr=dot(view.r,view.r),vv=dot(view.v,view.v),side=gate?Math.sign(dot(gate.n,minus(view.p,gate.c))):0;
  const chart={view,gate,mode:0,bent:false,depth:q=>dot(minus(q,view.p),view.d),
    after:q=>-side*dot(gate.n,minus(q,gate.c)),film:q=>{
      const d=minus(q,view.p),z=dot(d,view.d);
      return [dot(d,view.r)/rr/z,dot(d,view.v)/vv/z];
    },ray:uv=>{
      const d=unit(plus(along(view.d,view.r,uv[0]),times(view.v,uv[1])));
      let p=view.p;
      if(gate){
        work.glassPathReconstructions++;
        p=along(p,d,dot(gate.n,minus(gate.c,p))/dot(gate.n,d));
      }
      return {p,d};
    }};
  return {chart,domain:s=>coverage(domain,view,gate?clip(s.v,chart.after):s.v)};
}
