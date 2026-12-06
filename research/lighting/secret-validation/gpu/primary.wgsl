struct Shape {
  center: vec4f, u: vec4f, v: vec4f, n: vec4f, halfSize: vec4f,
  color: vec4f, edgeU: vec4f, edgeV: vec4f, centerLow:vec4f, edgeULow:vec4f, edgeVLow:vec4f,
}
struct View {
  eye: vec4f, forward: vec4f, right: vec4f, up: vec4f,
  lamp: vec4f, intensity: vec4f, size: vec4u, eyeLow:vec4f, forwardLow:vec4f, rightLow:vec4f, upLow:vec4f,
}
struct Hit { id: i32, t: f32, tLow:f32, n: vec3f }
@group(0) @binding(0) var<storage,read> shapes: array<Shape>;
@group(0) @binding(1) var<uniform> view: View;
const INF = 1e30;
fn onFlat(p: vec3f, core: vec3f) -> bool {
  let outside = abs(p) > core;
  return dot(vec3u(outside),vec3u(1u)) <= 1u;
}
// The squared distance from a ray to the rounded box core is quadratic
// between successive crossings of its six core planes.
fn fillet(o: vec3f, d: vec3f, h: vec3f, r: f32, end: f32) -> f32 {
  var enter = -INF; var leave = INF;
  for (var k=0u; k<3u; k++) {
    if (d[k]==0) { if (abs(o[k])>h[k]) {return INF;} }
    else {
      let a=(-h[k]-o[k])/d[k]; let b=(h[k]-o[k])/d[k];
      enter=max(enter,min(a,b)); leave=min(leave,max(a,b));
    }
  }
  let core=h-vec3f(r); var start=max(1e-10,enter); let last=min(leave,end);
  if (start>last || leave<=1e-10) {return INF;}
  if (enter>1e-10){
    let p=o+d*enter; let off=max(abs(p)-core,vec3f(0));
    if(onFlat(p,core) || dot(off,off)<=r*r){return enter;}
  }
  var cuts:array<f32,7>; var count=0u;
  for(var k=0u;k<3u;k++) {
    if(d[k]==0){continue;}
    for(var side=-1;side<=1;side+=2){
      let t=(f32(side)*core[k]-o[k])/d[k];
      if(t<=start || t>=last){continue;}
      var j=count;
      while(j>0u){if(cuts[j-1u]<=t){break;} cuts[j]=cuts[j-1u]; j--;}
      cuts[j]=t;count++;
    }
  }
  cuts[count]=last;
  for(var i=0u;i<=count;i++){
    let stop=cuts[i];if(stop<=start){continue;}
    let mid=o+d*(start+(stop-start)*0.5);let mask=abs(mid)>core;
    let dir=select(vec3f(0),d,mask);
    let q=select(vec3f(0),(o-sign(mid)*core)+d*start,mask);
    let a=dot(dir,dir); let b=dot(q,dir);let c=dot(q,q)-r*r;
    let disc=b*b-a*c;
    if(a>0 && disc>=0){
      let root=-b-select(-sqrt(disc),sqrt(disc),b>=0);
      let x=root/a;var y=x;if(root!=0){y=c/root;}
      for(var j=0;j<2;j++){let dt=select(min(x,y),max(x,y),j==1);
        if(dt>=0 && start+dt<=stop && start+dt>1e-10){return start+dt;}
      }
    }
    start=stop;
  }
  return select(INF,leave,leave<=end && onFlat(o+d*leave,core));
}
fn renorm(a:f32,b:f32)->vec2f{let v=a+b;return vec2f(v,b-(v-a));}
fn dsAdd(a:vec2f,b:vec2f)->vec2f{
 let s=a.x+b.x;let v=s-a.x;return renorm(s,((b.x-v)+(a.x-(s-v)))+(a.y+b.y));
}
fn dsMul(a:vec2f,b:vec2f)->vec2f{
 let h=a.x*b.x;return renorm(h,fma(a.x,b.x,-h)+(a.x*b.y+a.y*b.x));
}
fn dsDiv(a:vec2f,b:vec2f)->vec2f{
 let h=a.x/b.x;let rem=dsAdd(a,-dsMul(vec2f(h,0),b));return renorm(h,(rem.x+rem.y)/b.x);
}
fn less(a:vec2f,b:vec2f)->bool{return a.x<b.x||(a.x==b.x&&a.y<b.y);}
struct Ray {dir:vec3f,lo:vec3f,ix:vec2u}
fn rayPoint(k:u32,t:vec2f,d:Ray)->vec2f{
 return dsAdd(vec2f(view.eye[k],view.eyeLow[k]),dsMul(t,vec2f(d.dir[k],d.lo[k])));
}
fn within(edge:vec4f,low:vec4f,t:vec2f,d:Ray)->bool{
 let q=rayPoint(u32(edge.x),t,d);return !less(q,vec2f(edge.y,low.y))&&!less(vec2f(edge.z,low.z),q);
}
// A conservative preliminary slab locates a short ray segment near the body.
fn nearBody(o:vec3f,d:vec3f,h:vec3f,end:f32)->f32{
 let margin=8e-6*(1+length(o)+length(h));let limit=h+margin;
 var entry=0.0;var exit=end;
 for(var k=0u;k<3;k++){
   if(d[k]==0){if(abs(o[k])>limit[k]){return INF;}}
   else{let a=(-limit[k]-o[k])/d[k];let b=(limit[k]-o[k])/d[k];entry=max(entry,min(a,b));exit=min(exit,max(a,b));}
 }return select(INF,entry,entry<exit);
}
fn trace(origin:vec3f,ray:Ray,skip:i32,end:f32,anchor:bool,keys:PointKey)->Hit {
  let dir=ray.dir;var hit=Hit(-1,end,0,vec3f(0));
  let offset=select(0u,u32(bank[0].z),anchor);
  for(var i=0u;i<u32(bank[0].y);i++){
    if(i32(i)==skip){continue;}
    let s=shapes[i+offset];let rel=origin-s.center.xyz;
    var t=INF;var tLow=0.0;var normal=s.n.xyz;
    if(s.center.w==0){
      if(skip>=0){
        let live=u32(bank[0].w);var at=u32(bank[1u+8u*i+3u].z);
        if(!anchor&&live>0){at=u32(bank[live+2+i].y);}
        if(sheetShades(at,origin,keys)){return Hit(i32(i),0,0,normal);}
        continue;
      }
      let den=dot(normal,dir);
      if(den==0){continue;}
      if(s.edgeU.w!=0){
        let k=u32(s.centerLow.w);let q=dsDiv(dsAdd(vec2f(s.center[k],s.centerLow[k]),-vec2f(view.eye[k],view.eyeLow[k])),vec2f(dir[k],ray.lo[k]));
        if(q.x<=1e-10){continue;}
        let err=8e-6*max(abs(q.x),1.0);
        if(q.x>hit.t+err){continue;}
        if(hit.id>=0 && abs(q.x-hit.t)<=err && shapes[u32(hit.id)+offset].edgeU.w!=0){
          if(!nearerWide(s,shapes[u32(hit.id)+offset],wideRay(ray.ix))){continue;}
        }else if(!less(q,vec2f(hit.t,hit.tLow))){continue;}
        let pu=rayPoint(u32(s.edgeU.x),q,ray).x;let pv=rayPoint(u32(s.edgeV.x),q,ray).x;
        let uv=vec2f(pu,pv);let lo=vec2f(s.edgeU.y,s.edgeV.y);let hi=vec2f(s.edgeU.z,s.edgeV.z);
        let gap=min(uv-lo,hi-uv);let g=min(gap.x,gap.y);
        let spatialErr=8e-6*max(1.0,max(max(abs(pu),abs(pv)),abs(q.x)*length(dir)+length(origin)));
        if(g< -spatialErr){continue;}
        if(g<=spatialErr && !insideWide(s,wideRay(ray.ix),k)){continue;}
        t=q.x;tLow=q.y;
      }else{
        t=-dot(normal,rel)/den;
        if(t<=1e-10 || t>=hit.t){continue;}
        let p=rel+dir*t;let span=max(abs(dot(p,s.u.xyz)),abs(dot(p,s.v.xyz)));
        let uncertainty=8e-6*(1+length(s.u.xyz)+length(s.v.xyz))*(1+length(rel)+abs(t)*length(dir));
        if(abs(span-1)<=uncertainty){if(!insideOblique(s,wideRay(ray.ix))){continue;}}
        else if(span>1){continue;}
      }
    } else {
      let axes=mat3x3f(s.u.xyz,s.v.xyz,s.n.xyz);
      var o=rel*axes;var d=dir*axes;var base=0.0;
      if(skip<0){
        base=nearBody(o,d,s.halfSize.xyz,hit.t);
        if(base>=hit.t){continue;}
        let rayWide=wideRay(ray.ix);
        let near=localWide(s,rayWide,base);o=near[0];d=near[1];
      }
      let dt=fillet(o,d,s.halfSize.xyz,s.halfSize.w,hit.t-base);
      if(dt>=hit.t-base){continue;}
      if(skip>=0 && outsideLampHull(i,origin,anchor)){continue;}
      let param=combine(scalarDigits(base),scalarDigits(dt),1);
      t=asFloat(param);tLow=asFloat(combine(param,scalarDigits(t),-1));
      let p=o+d*dt;
      normal=normalize(axes*(sign(p)*max(abs(p)-(s.halfSize.xyz-vec3f(s.halfSize.w)),vec3f(0))));
    }
    hit=Hit(i32(i),t,tLow,select(normal,-normal,dot(normal,dir)>0));
    if(skip>=0){return hit;}
  }
  return hit;
}
fn cameraRay(pixel:vec2u)->Ray{
  let xy=vec2f(pixel)+0.5-vec2f(view.size.xy)*0.5;
  var ray:Ray;ray.ix=pixel;
  for(var k=0u;k<3;k++){
    let x=dsMul(vec2f(view.right[k],view.rightLow[k]),vec2f(xy.x,0));
    let y=dsMul(vec2f(view.up[k],view.upLow[k]),vec2f(-xy.y,0));
    let q=dsAdd(dsAdd(vec2f(view.forward[k],view.forwardLow[k]),x),y);
    ray.dir[k]=q.x;ray.lo[k]=q.y;
  }return ray;
}
fn direct(id:i32,p:vec3f,n:vec3f,anchor:bool,keys:PointKey)->vec3f{
  let live=u32(bank[0].w);var lamp=view.lamp.xyz;var power=view.intensity.xyz;
  if(anchor&&live>0){lamp=bank[live].xyz;power=bank[live+1].xyz;}
  let shape=shapes[u32(id)+select(0u,u32(bank[0].z),anchor)];
  let l=lamp-p;let c=dot(n,l);
  let q=1u+8u*u32(id);let ls=u32(bank[q+3].y);var emitted=vec3f(0);
  for(var j=0u;j<u32(bank[ls].x);j++){
    let term=item(ls,j);let powers=vec3u(bank[term].xyz);let d=p-shape.center.xyz;var value=1.0;
    for(var k=0u;k<3;k++){for(var l=0u;l<powers[k];l++){value*=d[k];}}
    emitted+=value*bank[term+1].xyz;
  }
  if(c<=0){return emitted;}
  if(trace(p,Ray(l,vec3f(0),vec2u(0)),id,1.0,anchor,keys).id>=0){return emitted;}
  let r=dot(l,l);
  return emitted+shape.color.xyz*power*(c/(r*sqrt(r)));
}
