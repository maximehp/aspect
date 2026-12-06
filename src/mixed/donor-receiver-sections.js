import {along,cross,dot,minus,times,unit} from './region-geometry.js';

// All visible chords from a sphere to a finite face lie in the convex hull
// of those two bodies. A plane tangent to the sphere through a receiver
// edge supports that hull whenever all the receiver vertices are inside.
function tangentSupports(ball,vertices,tolerance,planes){
  for(let i=0;i<vertices.length;i++){
    const a=vertices[i],b=vertices[(i+1)%vertices.length],u=unit(minus(b,a)),delta=minus(ball.c,a);
    const radial=along(delta,u,-dot(delta,u)),distance=Math.hypot(...radial);
    if(distance<=ball.r+tolerance)continue;
    const v=times(radial,1/distance),w=cross(u,v),cos=ball.r/distance;
    for(const sign of [-1,1]){
      const n=along(times(v,cos),w,sign*Math.sqrt(1-cos*cos)),offset=dot(n,a)-tolerance;
      if(vertices.every(q=>dot(n,q)>=offset))planes.push([n,offset]);
    }
  }
}
export function sphereReceiverDonors(ball,target,donors,excluded){
  const planes=[],scale=1+ball.r+Math.hypot(...minus(ball.c,target.c));
  const tolerance=2e-6*scale;
  tangentSupports(ball,target.v,tolerance,planes);
  const low=target.lo.map((v,k)=>Math.min(v,ball.c[k]-ball.r)-tolerance);
  const high=target.hi.map((v,k)=>Math.max(v,ball.c[k]+ball.r)+tolerance);
  return donors.filter(t=>!excluded.has(t.mediumIndex) &&
    !low.some((v,k)=>t.every(q=>q[k]<v) || t.every(q=>q[k]>high[k])) &&
    !planes.some(([n,h])=>t.every(q=>dot(n,q)<h)));
}

// The camera compiler emits an edge only if an exterior ray can continue
// from the ball, through the edge, to the receiver. The terminal chart
// clips in its two selected world coordinates. Build one tangent plane
// through each side of THAT rectangle, including for an oblique receiver.
// If both ends violate the same plane, every inverse along this edge
// would land outside the same chart coordinate. A pupil chart uses only
// the forward half-space and the solid interior test.
export function lensEdgeSupport(ball,target,pupil){
  const n=target.n,drop=n.map(Math.abs).indexOf(Math.max(...n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  const tolerance=8e-6*(1+ball.r+Math.max(...ball.c.map(Math.abs),...target.lo.map(Math.abs),...target.hi.map(Math.abs)));
  const depth=dot(n,minus(ball.c,target.c)),side=Math.sign(depth);
  const separated=Math.abs(depth)>(ball.r+tolerance)*Math.hypot(...n);
  const planes=[];
  if(!pupil && separated){
    const vertices=[[0,0],[1,0],[1,1],[0,1]].map(([i,j])=>{
      const q=target.c.slice();
      q[x]=i?target.hi[x]+tolerance:target.lo[x]-tolerance;
      q[y]=j?target.hi[y]+tolerance:target.lo[y]-tolerance;
      q[drop]-=(n[x]*(q[x]-target.c[x])+n[y]*(q[y]-target.c[y]))/n[drop];
      return q;
    });
    tangentSupports(ball,vertices,tolerance,planes);
  }
  const inside=q=>Math.hypot(...minus(q,ball.c))<ball.r-tolerance;
  const past=q=>side*dot(n,minus(q,target.c))< -tolerance*Math.hypot(...n);
  return (a,b)=>(inside(a) && inside(b)) || (separated && past(a) && past(b)) ||
    planes.some(([normal,h])=>dot(normal,a)<h && dot(normal,b)<h);
}

function donorVertices(bank,offset){
  const v=i=>Array.from(bank.subarray(4*i,4*i+3));
  const root=v(offset),a=v(offset+2),b=v(offset+3),c=v(offset+4),det=dot(a,cross(b,c));
  return [root,...[cross(b,c),cross(c,a),cross(a,b)].map(n=>along(root,n,1/det))];
}
export function preparedDonorGeometry(bank,layout,cache){
  if(cache.donorWorldGeometry)return cache.donorWorldGeometry;
  const donors=[];
  for(let j=0;j<layout.mediumCount;j++){
    const base=bank[4*(layout.mediumBase+j)],n=bank[4*(base+4)],tree=bank[4*(base+4)+1];
    for(let i=0;i<n;i++){
      const offset=bank[4*(tree+2*i+1)+3];if(offset<0)continue;
      const vertices=donorVertices(bank,offset);vertices.offset=offset;vertices.mediumIndex=j;donors.push(vertices);
    }
  }
  cache.donorWorldGeometry=donors;return donors;
}

// Where a terminal face crosses a tetrahedron, the donor endpoint changes
// along a finite straight segment in receiver coordinates. The same sections
// apply to every lens, camera pose and incidence branch on that receiver.
export function donorReceiverSections(bank,layout,cache,target,work){
  const saved=cache.donorReceiverSections??=new Map();
  if(saved.has(target.i))return saved.get(target.i);
  const sections=new Map(),n=target.n;
  const id=p=>p.map(v=>Math.round(v*1e7)).join(',');
  function add(a,b){
    if(a.every((v,k)=>v===b[k]))return;
    if(a.some((v,k)=>Math.min(v,b[k])>target.hi[k]+1e-6 || Math.max(v,b[k])<target.lo[k]-1e-6))return;
    const pair=[id(a),id(b)].sort().join('/');if(!sections.has(pair))sections.set(pair,[a,b]);
  }
  for(const points of preparedDonorGeometry(bank,layout,cache)){
    const heights=points.map(p=>dot(n,minus(p,target.c)));
    const tol=1e-6*Math.max(1,Math.hypot(...minus(points[1],points[0])));
    if(Math.min(...heights)>tol || Math.max(...heights)<-tol)continue;
    for(let skip=0;skip<4;skip++){
      work.dustReceiverFaceSections=(work.dustReceiverFaceSections??0)+1;
      work.dustPathReconstructions++;
      const face=[0,1,2,3].filter(i=>i!==skip);
      if(face.every(i=>Math.abs(heights[i])<=tol)){
        for(let i=0;i<3;i++)add(points[face[i]],points[face[(i+1)%3]]);continue;
      }
      const cuts=[];
      for(let i=0;i<3;i++){
        const a=face[i],b=face[(i+1)%3],h=heights[a],v=heights[b];
        if(Math.abs(h)<=tol)cuts.push(points[a]);
        else if(Math.abs(v)>tol && h*v<0)cuts.push(along(points[a],minus(points[b],points[a]),h/(h-v)));
      }
      if(cuts.length===2)add(...cuts);
    }
  }
  const list=[...sections.values()];saved.set(target.i,list);return list;
}
