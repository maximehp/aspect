// Every exit line from a homogeneous sphere and a fixed eye lies in the
// meridian of its donor point. For one finite edge all such lines touch the
// launch ball inside a common slab around the edge's middle meridian.
import {cross,dot,minus,plus,times} from './region-geometry.js';

export function meridianEdgeSupport(eye,ball,receiver,axes,low,high,work,virtual){
  const center=ball.c,n=receiver.n,length=v=>Math.hypot(...v);
  const axial=minus(center,eye),distance=length(axial),axis=times(axial,1/distance);
  const magnitude=1+ball.r+Math.max(...center.map(Math.abs),...eye.map(Math.abs),...receiver.c.map(Math.abs),...low.map(Math.abs),...high.map(Math.abs));
  if(!(distance>ball.r+1e-5*magnitude) || !(dot(n,n)>0))return;
  const points=new WeakMap();
  function endpoint(world){
    if(points.has(world))return points.get(world);
    work.meridianEndpointBounds=(work.meridianEndpointBounds??0)+1;
    const q=virtual?virtual(world):world,v=minus(q,center),radial=cross(axis,v);
    const shape={q,v,radial,den:dot(n,v),height:dot(n,minus(q,receiver.c)),guard:1e-5*(magnitude+length(v))};
    points.set(world,shape);return shape;
  }
  return (x,y)=>{
    work.meridianEdgeTests=(work.meridianEdgeTests??0)+1;
    const a=endpoint(x),b=endpoint(y);
    const middle=plus(a.radial,b.radial),size=length(middle);
    if(!(size>a.guard+b.guard))return false;
    const normal=times(middle,1/size),tangent=cross(normal,axis);
    // The strictly positive transverse projection bounds the distance to
    // the optical axis everywhere on the edge, including its midpoints.
    const near=Math.min(dot(normal,a.radial),dot(normal,b.radial));
    const pad=Math.max(a.guard,b.guard);
    if(!(near>pad))return false;
    const radius=ball.r+pad;
    const width=radius*(Math.max(Math.abs(dot(normal,a.v)),Math.abs(dot(normal,b.v)))+pad)/near+pad;
    if(!(width<radius))return false;
    // Maximize |g·(P-C)| over the enclosing ball and meridional slab.
    const extent=g=>Math.min(radius*length(g),
      radius*Math.hypot(dot(g,axis),dot(g,tangent))+width*Math.abs(dot(g,normal)));
    const denRadius=extent(n)+pad,sign=Math.sign(a.den);
    if(!(a.den*sign>denRadius && b.den*sign>denRadius) || !(a.height*b.height>0) ||
       Math.min(Math.abs(a.height),Math.abs(b.height))<pad)return false;
    // An actual physical miss can still emit a chord in the historical
    // rectangular broad phase. Require every endpoint image to land on
    // the same outside coordinate side before removing a subdivision.
    for(let j=0;j<2;j++)for(let side=0;side<2;side++){
      const k=axes[j],bound=side?high[j]+pad:low[j]-pad,orientation=sign*(side?1:-1);
      function beyond(p){
        work.meridianCoordinateBounds=(work.meridianCoordinateBounds??0)+1;
        const u=p.q[k]-bound,h=p.height;
        const value=u*p.den-p.v[k]*h;
        const g=n.map((v,i)=>(i===k?h:0)-u*v);
        const error=pad*(1+Math.abs(p.den)+Math.abs(h)+length(p.v)+Math.abs(u));
        return orientation*value>extent(g)+error;
      }
      if(beyond(a) && beyond(b))return true;
    }
    return false;
  };
}
