// Probability that a cosine ray of length ell intersects any parallel finite
// material. Slopes live in a common physical tangent plane. Each donor is a
// true parallelogram clipped to a concentric disk, with density
// 1 / (pi*(1+x*x+y*y)^2). Its boundary primitive cancels shared material edges.
const pi=Math.PI,tau=2*pi,cross=(a,b)=>a[0]*b[1]-a[1]*b[0],dot=(a,b)=>a[0]*b[0]+a[1]*b[1],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],add=(a,b,t)=>[a[0]+t*b[0],a[1]+t*b[1]];
const between=(t,a,b)=>t>a+2e-13&&t<b-2e-13;
function diskCuts(a,v,R){
 const z=dot(v,v),b=dot(a,v),c=dot(a,a)-R*R,delta=b*b-z*c;if(delta<=0||!z)return [];
 const t=-(b+(b<0?-1:1)*Math.sqrt(delta));return [t/z,c/t].sort((x,y)=>x-y);
}
function inside(g,x,tol=0){
 return g.e.every(([a,v])=>cross(v,sub(x,a))>=-tol);
}
export function parallelNearMass(model,u,v){
 if(!model?.polys.length)return 0;
 const x=[model.xAxis[0]*u+model.yAxis[0]*v,model.xAxis[1]*u+model.yAxis[1]*v],groups=[];
 for(const f of model.polys){
  const R=f.r,scale=1/f.h;
  if(x[0]<f.box[0]-f.reach||x[0]>f.box[1]+f.reach||x[1]<f.box[2]-f.reach||x[1]>f.box[3]+f.reach)continue;
  const pts=f.points.map(p=>[(p[0]-x[0])*scale,(p[1]-x[1])*scale]),e=pts.map((p,i)=>[p,sub(pts[(i+1)%pts.length],p)]);
  const g={r:R,e,fullDisk:false};g.fullDisk=e.every(([a,d])=>cross(d,[-a[0],-a[1]])>=R*Math.hypot(...d));
  if(!g.fullDisk&&!inside(g,[0,0])&&!e.some(([a,b])=>{const t=Math.max(0,Math.min(1,-dot(a,b)/dot(b,b))),p=add(a,b,t);return dot(p,p)<=R*R;}))continue;
  groups.push(g);
 }
 let result=0;
 // Integrate the straight portions on the boundary of the union.
 for(const [i,g]of groups.entries()){
  if(g.fullDisk)continue;
  for(const [a,d]of g.e){
   const cuts=[0,1],self=diskCuts(a,d,g.r);if(self.length!==2)continue;
   const lo=Math.max(0,self[0]),hi=Math.min(1,self[1]);if(hi<=lo)continue;cuts[0]=lo;cuts[1]=hi;
   for(const o of groups)if(o!==g){
    for(const t of diskCuts(a,d,o.r))if(between(t,lo,hi))cuts.push(t);
    if(!o.fullDisk)for(const [b,f]of o.e){const den=cross(d,f);if(Math.abs(den)<1e-14)continue;const t=cross(sub(b,a),f)/den;if(between(t,lo,hi))cuts.push(t);}
   }
   cuts.sort((a,b)=>a-b);
   for(let j=1;j<cuts.length;j++){
    const l=cuts[j-1],r=cuts[j];if(r-l<2e-13)continue;const m=add(a,d,(l+r)/2);
    const covered=groups.some((s,k)=>{
     if(k===i||dot(m,m)>=s.r*s.r)return false;if(s.fullDisk)return true;
     let coincident=false;for(const [p,e]of s.e){
      const h=cross(e,sub(m,p)),eps=5e-13*(1+Math.hypot(...e)*Math.hypot(...sub(m,p)));
      if(h< -eps)return false;if(Math.abs(h)<=eps&&dot(e,d)>0)coincident=true;
     }return !coincident||k<i;
    });
    if(covered)continue;const A=dot(d,d),B=dot(a,d),z=cross(a,d),H=Math.sqrt(A+z*z);
    result+=z/H*Math.atan2((r-l)*A*H,H*H+(A*r+B)*(A*l+B));
   }
  }
 }
 // All range circles share a centre. Only their actually exposed angles count.
 for(const R of new Set(groups.map(g=>g.r))){
  const same=groups.filter(s=>s.r===R),far=groups.filter(s=>s.r>R),cuts=[0,tau];
  for(const s of [...same,...far])if(!s.fullDisk)for(const [a,d]of s.e){
   for(const t of diskCuts(a,d,R))if(t>=-2e-12&&t<=1+2e-12){const p=add(a,d,t),z=Math.atan2(p[1],p[0]);cuts.push(z<0?z+tau:z);}
  }
  cuts.sort((a,b)=>a-b);for(let j=1;j<cuts.length;j++){
   const a=cuts[j-1],b=cuts[j],p=[R*Math.cos((a+b)/2),R*Math.sin((a+b)/2)];if(same.some(s=>s.fullDisk||inside(s,p))&&!far.some(s=>s.fullDisk||inside(s,p)))result+=(b-a)*R*R/(1+R*R);
  }
 }
 return Math.min(1,Math.max(0,result/tau));
}
