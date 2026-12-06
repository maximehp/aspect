// In homogeneous film coordinates D=F+xR+yV the projected ball has the
// conic r²(D·D)-|(E-C)×D|²=0. When its entire body is on the eye side
// of the named rear plane, the two sides name the foreground and background.
// A bounded strip retains the packet's floating-point tangent convention.
const sub=(a,b)=>a.map((v,k)=>v-b[k]);
const dot=(a,b)=>a.reduce((v,x,k)=>v+x*b[k],0);
const cross=(a,b)=>a.map((_,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
export function sphereContours(eyeView,put,stats) {
  const programs=new Map();
  return (rear,sphere)=>{
    if(!rear || rear.r || sphere?.r<=0 || !sphere)return -1;
    const {eye,r,v,f}=eyeView,off=sub(eye,sphere.c);
    const guard=.00006*(1+Math.hypot(...off)+Math.hypot(...sub(eye,rear.c))+sphere.r);
    const side=Math.sign(dot(rear.n,sub(eye,rear.c)));
    if(side*dot(rear.n,sub(sphere.c,rear.c))<sphere.r+guard ||
       -dot(f,off)<=sphere.r+guard || Math.hypot(...off)<=sphere.r+guard)return -1;
    const key=sphere.i+'/'+rear.i;
    if(programs.has(key))return programs.get(key);
    const basis=[r,v,f],axis=basis.map(b=>cross(off,b));
    const q=(i,j)=>sphere.r*sphere.r*dot(basis[i],basis[j])-dot(axis[i],axis[j]);
    const norm=basis.reduce((sum,b)=>sum+Math.hypot(...b),0);
    const tol=.00004*norm*norm*(1+dot(off,off)+sphere.r*sphere.r);
    const at=put(q(0,0),2*q(0,1),q(1,1),tol);
    put(2*q(0,2),2*q(1,2),q(2,2),Number(!rear.contacts && [0,2].includes(rear.kind)));
    programs.set(key,at);stats.projectedSphereContours=programs.size;
    return at;
  };
}
export const sphereContourWGSL=`
fn sphereRegion(row:vec4i,uv:vec2f)->vec2i{
  let at=-1-row.z;let q=viewRegions[at];let linear=viewRegions[at+1];
  let z=dot(q.xyz,vec3f(uv.x*uv.x,uv.x*uv.y,uv.y*uv.y))+dot(linear.xyz,vec3f(uv,1));
  if(z>q.w){return vec2i(row.y,-4);}
  if(z< -q.w){viewTerminal=linear.w>0.;return vec2i(row.x,-1);}
  return row.xy;
}`;
