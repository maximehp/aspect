// Split material charts along actual noncoplanar sheet intersections.
// A convex nonrectangular cell is parameterized by nonsingular bilinear quadrilaterals.
const det=(a,b)=>a[0]*b[1]-a[1]*b[0],diff=(a,b)=>a.map((v,k)=>v-b[k]),mix=(a,b,t)=>a.map((v,k)=>v+t*(b[k]-v));
const dot=(a,b)=>a.reduce((s,v,k)=>s+v*b[k],0);
const square=c=>{const [a,b,y,z]=c.bounds;return [[a,y],[b,y],[b,z],[a,z]];};
function bounds(poly){return [Math.min(...poly.map(x=>x[0])),Math.max(...poly.map(x=>x[0])),Math.min(...poly.map(x=>x[1])),Math.max(...poly.map(x=>x[1]))];}
function doubleArea(p){return p.reduce((s,x,k)=>s+det(diff(x,p[0]),diff(p[(k+1)%p.length],p[0])),0);}
export function quadAt(v,u,t){return mix(mix(v[0],v[1],(u+1)/2),mix(v[3],v[2],(u+1)/2),(t+1)/2);}
export function quadCoords(v,p){
 const b=diff(v[1],v[0]),c=diff(v[3],v[0]),d=diff(diff(v[2],v[3]),b),q=diff(p,v[0]);
 const A=det(b,d),B=det(b,c)-det(q,d),C=-det(q,c),root=Math.sqrt(Math.max(0,B*B-4*A*C));
 const u=B>=0?-2*C/(B+root):(-B+root)/(2*A);
 const axis=c.map((x,k)=>x+d[k]*u),rem=q.map((x,k)=>x-b[k]*u);
 return [2*u-1,2*dot(rem,axis)/dot(axis,axis)-1];
}
export function withinQuad(v,p){
 return v.every((x,k)=>{const edge=diff(v[(k+1)%4],x);return det(edge,diff(p,x))>=-2e-13*Math.hypot(...edge);});
}
export function divideQuad(c,axis){
 const v=c.uvQuad,m=axis===0?mix(v[0],v[1],.5):mix(v[0],v[3],.5),n=axis===0?mix(v[3],v[2],.5):mix(v[1],v[2],.5);
 return (axis===0?[[v[0],m,n,v[3]],[m,v[1],v[2],n]]:[[v[0],v[1],n,m],[m,n,v[2],v[3]]]).map(q=>({...c,bounds:bounds(q),uvQuad:q}));
}
function segment(a,b,poly){
 let lo=0,hi=1;
 for(let i=0;i<poly.length;i++){
  const v=poly[i],e=diff(poly[(i+1)%poly.length],v),u=det(e,diff(a,v)),w=det(e,diff(b,v));
  if(u<0&&w<0)return false;if(u>=0&&w>=0)continue;
  const t=u/(u-w);if(u<0)lo=Math.max(lo,t);else hi=Math.min(hi,t);
 }
 return (hi-lo)*Math.hypot(...diff(a,b))>1e-9;
}
export function clipHalfPlane(poly,d,sign){
 const r=[];for(let i=0;i<poly.length;i++){
  const a=poly[i],b=poly[(i+1)%poly.length],x=d[i]*sign,y=d[(i+1)%poly.length]*sign;
  if(x>=0)r.push(a);if(x*y<0)r.push(mix(a,b,x/(x-y)));
 }
 return r.filter((v,i)=>Math.hypot(...diff(v,r[(i+r.length-1)%r.length]))>1e-12);
}
function intersection(f,g){
 const pts=[],corners=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([u,v])=>g.center.map((x,k)=>x+g.axisU[k]*u+g.axisV[k]*v));
 const h=corners.map(x=>dot(f.normal,diff(x,f.center))),tol=1e-12*(1+Math.hypot(...g.axisU)+Math.hypot(...g.axisV));
 if(Math.max(...h.map(Math.abs))<tol)return null;
 for(let j=0;j<4;j++){const k=(j+1)%4;if(Math.abs(h[j])<=tol)pts.push(corners[j]);else if(Math.abs(h[k])>tol&&h[j]*h[k]<0)pts.push(mix(corners[j],corners[k],h[j]/(h[j]-h[k])));}
 if(pts.length<2)return null;
 const uv=pts.map(x=>{const d=diff(x,f.center);return [dot(f.dualU,d),dot(f.dualV,d)];});
 let pair=null,longest=1e-9;for(let i=0;i<uv.length;i++)for(let j=0;j<i;j++){const d=Math.hypot(...diff(uv[i],uv[j]));if(d>longest){longest=d;pair=[uv[i],uv[j]];}}
 return pair;
}
export function materialCells(c,poly){
 const box=bounds(poly),area=doubleArea(poly);
 if(poly.length===4&&Math.abs(area-2*(box[1]-box[0])*(box[3]-box[2]))<=1e-12*area)return [{...c,bounds:box,uvQuad:undefined}];
 if(poly.length===4)return [{...c,bounds:box,uvQuad:poly}];
 const center=poly.reduce((s,v)=>s.map((x,k)=>x+v[k]/poly.length),[0,0]);
 return poly.map((v,i)=>{const q=[v,mix(v,poly[(i+1)%poly.length],.5),center,mix(v,poly[(i+poly.length-1)%poly.length],.5)];return {...c,bounds:bounds(q),uvQuad:q};});
}
export function contactSegments(w){return w.faces.map((f,i)=>w.faces.flatMap((g,j)=>{if(i===j)return [];const pair=intersection(f,g);return pair?[pair]:[];}));}
export function conformContacts(w,desc,splitEnds=false){
 const lines=contactSegments(w);
 let split=0,endCuts=0;
 const charts=desc.charts.flatMap(c=>{
  if(c.axes||c.dead)return [c];
  const original=c.uvQuad??square(c);let polys=[original];
  for(const [a,b] of lines[c.owner]){
   const edge=diff(b,a),len=Math.hypot(...edge);
   polys=polys.flatMap(poly=>{
    const d=poly.map(v=>det(edge,diff(v,a))/len).map(x=>Math.abs(x)<2e-10?0:x);
    if(Math.min(...d)>=0||Math.max(...d)<=0||!segment(a,b,poly))return [poly];
    const halves=[clipHalfPlane(poly,d,1),clipHalfPlane(poly,d,-1)];
    if(halves.some(p=>p.length<3||doubleArea(p)<1e-10*doubleArea(poly)))return [poly];
    split++;
    if(!splitEnds)return halves;
    let parts=halves;
    for(const end of [a,b]){
     // Once the finite edge stops, the two traces can meet again. The
     // endpoint must be a mesh vertex to give that continuation its own edge.
     if(!poly.every((x,i)=>det(diff(poly[(i+1)%poly.length],x),diff(end,x))>=-1e-13))continue;
     parts=parts.flatMap(cell=>{
      const dist=cell.map(v=>dot(diff(v,end),edge)/len).map(v=>Math.abs(v)<2e-10?0:v);
      if(Math.min(...dist)>=0||Math.max(...dist)<=0)return [cell];
      const next=[clipHalfPlane(cell,dist,1),clipHalfPlane(cell,dist,-1)];
      if(next.some(p=>p.length<3||doubleArea(p)<1e-10*doubleArea(cell)))return [cell];
      endCuts++;return next;
     });
    }
    return parts;
   });
  }
  return polys.length===1?[c]:polys.flatMap(poly=>materialCells(c,poly));
 });
 return {...desc,charts,contactSplits:split,endpointSplits:endCuts};
}
