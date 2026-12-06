import {along,cross,dot,minus,times,unit} from './region-geometry.js';
import {filmBounds,segmentLookup} from './film-segments.js';

// A finite simplex edge enters or leaves an active impact interval where
// its meridional ray is tangent to the corresponding concentric sphere.
// Project this edge/rim incidence to its finite receiver. These curves
// belong to the geometry and the Fresnel pupil at every display size.
export function meridianPupilRims(axis,ball,target,edges,range,work){
  const cuts=[],seen=new Set(),drop=target.n.map(Math.abs).indexOf(Math.max(...target.n.map(Math.abs)));
  const axes=[(drop+1)%3,(drop+2)%3],r=ball.r,tolerance=.025*r;
  function clipped(a,b){
    let lo=0,hi=1;
    for(const k of axes){
      const delta=b[k]-a[k],low=target.lo[k]-1e-6,high=target.hi[k]+1e-6;
      if(Math.abs(delta)<1e-13){if(a[k]<low || a[k]>high)return;continue;}
      const u=(low-a[k])/delta,v=(high-a[k])/delta;
      lo=Math.max(lo,Math.min(u,v));hi=Math.min(hi,Math.max(u,v));
      if(lo>=hi)return;
    }
    const d=minus(b,a);return [along(a,d,lo),along(a,d,hi)];
  }
  for(const edge of edges){
    const a=edge.a.q,v=minus(edge.b.q,a),off=minus(a,ball.c),den=dot(v,v);
    if(den<1e-18)continue;
    const foot=-dot(off,v)/den,nearest=along(off,v,foot),disc=r*r-dot(nearest,nearest);
    const bounds=[0,1];
    if(disc>0){
      const dt=Math.sqrt(disc/den);
      for(const t of [foot-dt,foot+dt])if(t>0 && t<1)bounds.push(t);
    }
    bounds.sort((x,y)=>x-y);
    for(const impact of new Set(range.flatMap(b=>b>0?[b,-b]:[]))){
      function project(t){
        const X=along(a,v,t),radial=minus(X,ball.c),distance=Math.hypot(...radial);
        if(distance<r*(1-1e-8))return;
        const e=unit(radial),meridian=cross(axis,e),mag=Math.hypot(...meridian);if(mag<1e-9)return;
        const s=impact/distance,d=along(times(e,Math.sqrt(Math.max(0,1-s*s))),cross(times(meridian,1/mag),e),s);
        const slope=dot(d,target.n);if(Math.abs(slope)<1e-9)return;
        const depth=dot(minus(target.c,X),target.n)/slope;
        if(depth<=1e-7)return;
        return along(X,d,depth);
      }
      function trace(t,u,p,q,level){
        const mid=(t+u)/2,m=project(mid);
        const subdivide=()=>{
          trace(t,mid,p,m,level+1);trace(mid,u,m,q,level+1);
        };
        if(!m || !p || !q){
          if(level<9 && (p || m || q || level<2))subdivide();return;
        }
        // The projected parameter can approach infinity on either side
        // of a parallel landing. Cull curve pieces on the same exterior
        // side only after checking their interior turning point.
        if(level>1 && axes.some(k=>Math.min(p[k],m[k],q[k])>target.hi[k]+tolerance ||
            Math.max(p[k],m[k],q[k])<target.lo[k]-tolerance))return;
        const chord=minus(q,p),length=Math.hypot(...chord);
        const error=length?Math.hypot(...cross(chord,minus(m,p)))/length:Math.hypot(...minus(m,p));
        if(level<2 || level<10 && (error>tolerance || dot(minus(m,p),minus(q,m))<0)){subdivide();return;}
        const cut=clipped(p,q);if(!cut || Math.hypot(...minus(cut[0],cut[1]))<1e-6)return;
        const key=cut.map(point=>axes.map(k=>Math.round(point[k]*1e6)).join('/')).sort().join(':');
        if(seen.has(key))return;seen.add(key);cut.support=edge.id+'/'+impact;cuts.push(cut);
      }
      for(let i=1;i<bounds.length;i++){
        const t=bounds[i-1],u=bounds[i];
        if(Math.hypot(...along(off,v,(t+u)/2))>=r)trace(t,u,project(t),project(u),0);
      }
    }
  }
  work.dustPathReconstructions+=edges.length;
  work.meridianPupilRims=(work.meridianPupilRims??0)+cuts.length;
  return cuts;
}

export function pupilRimSectors(target,cuts){
  const drop=target.n.map(Math.abs).indexOf(Math.max(...target.n.map(Math.abs)));
  const x=(drop+1)%3,y=(drop+2)%3,pos=q=>[q[x],q[y]],det=(a,b)=>a[0]*b[1]-a[1]*b[0];
  const lookup=segmentLookup(cuts.map(c=>({c,uv:c.map(pos),box:filmBounds(c.map(pos))})));
  return sites=>{
    const uv=sites.map(pos),active=lookup(filmBounds(uv)),samples=new Map();
    if(!active.length)return [];
    const center=uv[0];
    for(let i=1;i<sites.length;i++){
      const d=minus(uv[i],center),hits=[];
      for(const {uv:[a,b],c} of active){
        const v=minus(b,a),off=minus(a,center),den=det(d,v);
        if(Math.abs(den)<1e-16)continue;
        const t=det(off,v)/den,h=det(off,d)/den;
        if(t>0 && t<1 && h>=0 && h<1)hits.push([t,c.support]);
      }
      hits.sort((a,b)=>a[0]-b[0]);
      const region=new Set();
      for(let k=0;k<hits.length;k++){
        const [a,support]=hits[k],b=hits[k+1]?.[0]??1;
        if(region.has(support))region.delete(support);else region.add(support);
        if(!region.size || b-a<1e-6)continue;
        const key=[...region].sort().join(':'),width=(b-a)*Math.hypot(...d);
        if(!samples.has(key) || samples.get(key).width<width){
          samples.set(key,{width,q:along(sites[0],minus(sites[i],sites[0]),(a+b)/2)});
        }
      }
    }
    return [...samples.values()].map(s=>s.q);
  };
}
