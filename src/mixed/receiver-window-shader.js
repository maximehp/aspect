import {roundApertureShader} from './round-aperture-shader.js';
// All addresses belong to the installed material expression. A mask restricts
// one oriented edge to an interval. Only masks whose scene-space bounds can
// reach that edge have entries; no query traces paths to discover a blocker.
export const receiverWindowShader=roundApertureShader+`
fn windowClip(it:vec2f,l:vec3f,o:vec2f,v:vec2f,coincident:bool)->vec2f{
  let h=dot(l.xy,o)+l.z;let m=dot(l.xy,v);
  if(abs(m)<2e-7){if(h< -2e-7 || (abs(h)<=2e-7 && !coincident)){return vec2f(1,-1);}return it;}
  let t= -h/m;if(m>0.){return vec2f(max(it.x,t),it.y);}return vec2f(it.x,min(it.y,t));
}
fn windowCosineArc(a:vec3f,b:vec3f,centerDirection:vec3f,n:vec3f)->f32{
  let delta=b-a;
  let m=cross(a,delta);let sn=length(m);let cs=dot(a,b);
  var k=sn*sn*(1./6.+3.*sn*sn/40.);
  if(cs<=0. || sn>=.01){k=atan2(sn,cs)/max(sn,1e-20)-1.;}
  return dot(n,cross(a-centerDirection,delta)+k*m);
}
var<private> windowGlossy:bool;
var<private> windowKernel:mat3x3f;
var<private> windowPole:vec3f;
var<private> windowEquator:vec3f;
var<private> windowOrientation:f32;
var<private> windowAbove:bool;
fn windowVectorArc(a:vec3f,b:vec3f,centerDirection:vec3f,n:vec3f)->f32{
  if(!windowGlossy){return windowCosineArc(a,b,centerDirection,n);}
  let A=normalize(windowKernel*a);let B=normalize(windowKernel*b);
  let N=vec3f(0.,0.,1.);
  if(windowAbove){return windowOrientation*windowCosineArc(A,B,windowPole,N);}
  if(A.z<=0. && B.z<=0.){return 0.;}
  var aClip=A;var bClip=B;var horizon=0.;
  if((A.z>0.)!=(B.z>0.)){
    let H=normalize(vec3f(mix(A.xy,B.xy,A.z/(A.z-B.z)),0.));
    // Every crossing is in the positive halfspace of the transformed
    // source plane. Its equatorial arc to this common longitude is unique.
    // Exit/entry pairs supply just the oriented missing horizon boundary.
    let M=windowEquator;
    let arc=atan2(cross(H,M).z,dot(H,M))-cross(windowPole,M-H).z;
    if(A.z>0.){bClip=H;horizon=arc;}else{aClip=H;horizon=-arc;}
  }
  return windowOrientation*(windowCosineArc(aClip,bClip,windowPole,N)+horizon);
}
fn windowArc(d:vec3f,slope:vec3f,lo:f32,hi:f32,centerDirection:vec3f,n:vec3f)->f32{
  if(hi<=lo){return 0.;}
  return windowVectorArc(normalize(d+lo*slope),normalize(d+hi*slope),centerDirection,n);
}
fn windowVertex(at:i32,uv:vec2f,d:vec2f,xPivot:bool)->f32{
  let q=expr[at].xyz+uv.x*expr[at+1].xyz+uv.y*expr[at+2].xyz;
  return select(d.x*q.x,d.y*q.y,xPivot)/q.z;
}
fn windowEndpoint(at:i32,id:i32,l:vec3f,o:vec2f,d:vec2f,uv:vec2f,xPivot:bool)->f32{
  if(id< -2){return windowVertex(at-3-id,uv,d,xPivot);}
  if(id<0){return select(1.,-1.,id== -1);}
  return -(dot(l.xy,o)+l.z)/dot(l.xy,d);
}
fn windowIntegral(at:i32,p:vec3f,n:vec3f,id:i32)->f32{
  let escape=expr[at+2];if(escape.z>=0. && p[i32(escape.z)]!=escape.w){return 0.;}
  let dir=vec4i(expr[at+1]);var lines:array<vec3f,384>;
  let body=shapes[id];let du=body.vertices[1].xyz-body.vertices[0].xyz;let dv=body.vertices[3].xyz-body.vertices[0].xyz;
  let delta=p-body.vertices[0].xyz;let uv=vec2f(dot(delta,du)/dot(du,du),dot(delta,dv)/dot(dv,dv));
  if(!windowGlossy && escape.z< -1.){let exact=roundWindow(at-2-i32(escape.z),p,n,uv);if(exact>=0.){return exact;}}
  let a=shapes[i32(expr[at].x)];let centerDirection=normalize(a.center.xyz-p);let base=a.vertices[0].xyz-p;
  if(windowGlossy){
    windowPole=normalize(windowKernel*centerDirection);windowAbove=true;var below=true;
    for(var i=0;i<4;i++){
      let z=(windowKernel*(a.vertices[i].xyz-p)).z;windowAbove=windowAbove && z>0.;below=below && z<=0.;
    }
    if(below){return 0.;}
    if(!windowAbove){
      let U=windowKernel*(a.vertices[1].xyz-a.vertices[0].xyz);
      let V=windowKernel*(a.vertices[3].xyz-a.vertices[0].xyz);
      let plane=cross(U,V);windowEquator=vec3f(normalize(plane.xy)*sign(dot(plane,windowPole)),0.);
    }
  }
  let u=a.vertices[1].xyz-a.vertices[0].xyz;let v=a.vertices[3].xyz-a.vertices[0].xyz;
  var total=0.;
  var edges=dir.zw;var regular=dir.w;var weight=0.;var clearAnchor=false;var supportList=0;var supportCount=dir.y;
  let directory=i32(expr[at].w);
  if(directory>0){
    let rules=at+directory;let fieldHasLiveSupports=expr[rules].y!=0.;
    for(var i=0;i<i32(expr[rules].x);i++){
      let box=expr[rules+1+3*i];
      if(all(uv>=box.xy) && all(uv<=box.zw)){
        let guard=expr[rules+2+3*i];
        let side=dot(guard.xy,uv)+guard.z-guard.w;
        if(side>=0.){
          let entry=vec4i(expr[rules+3+3*i]);
          if(entry.z<= -2){
            var inside=true;
            for(var f=0;f<entry.w;f++){
              let plane=expr[at+entry.x+f];if(dot(plane.xy,uv)+plane.z<0.){inside=false;break;}
            }
            if(!inside){continue;}
          }
          edges=entry.xy;regular=entry.w;clearAnchor=entry.z== -1 || entry.z== -2;
          if(entry.z>0){
            let b=at+entry.z;let basis=expr[b];let xy=(uv-basis.xy)*abs(basis.zw);
            weight=clamp(min(64.*(1.-max(abs(xy.x),abs(xy.y))),side/max(32.*guard.w,1e-30)),0.,1.);
            let c=expr[b+1];let h=expr[b+2];let k=expr[b+3];let x=xy.x;let y=xy.y;
            var value=((h.z*x+c.w+h.w*y)*x+c.y+(h.x+k.x*y)*y)*x+((k.y*y+h.y)*y+c.z)*y+c.x;
            if(basis.z<0.){
              let s=expr[b+4];let t=expr[b+5];let e=expr[b+6].x;
              let x2=x*x;let y2=y*y;let x3=x2*x;let y3=y2*y;let x4=x2*x2;let y4=y2*y2;
              value+=x4*(k.z+x*s.w+y*t.x)+x3*y*(k.w+y*t.y)+x2*y2*(s.x+y*t.z)+x*y3*(s.y+y*t.w)+y4*(s.z+y*e);
            }
            total=weight*value;
            if(weight==1.){edges.y=regular;}
          }
          if(entry.z>=0 && fieldHasLiveSupports){
            let list=vec4i(expr[at+edges.x-1]);let pick=select(list.xy,list.zw,entry.z>0 && weight<1.);
            supportList=pick.x;supportCount=pick.y;
          }
          break;
        }
      }
    }
  }
  if(!clearAnchor && edges.y==0 && weight==0.){return 0.;}
  if(clearAnchor){
    let a0=normalize(base);let a1=normalize(a.vertices[1].xyz-p);
    let a2=normalize(a.vertices[2].xyz-p);let a3=normalize(a.vertices[3].xyz-p);
    let clearSum=windowVectorArc(a0,a1,centerDirection,n)+windowVectorArc(a1,a2,centerDirection,n)+
      windowVectorArc(a2,a3,centerDirection,n)+windowVectorArc(a3,a0,centerDirection,n);
    return max(0.,clearSum*expr[at].z/(2.*pi));
  }
  let liveCount=supportCount;
  for(var i=0;i<liveCount;i++){
    var j=i;
    if(supportList>0){j=i32(expr[at+supportList+1+i/4][i%4]);}
    let b=at+dir.x+5*j;let g=expr[b+3].xyz;let h=expr[b+4].xyz;
    lines[j]=select(vec3f(0,0,1),expr[b].xyz+uv.x*expr[b+1].xyz+uv.y*expr[b+2].xyz,
      dot(g.xy,uv)+g.z>=0. && dot(h.xy,uv)+h.z>=0.);
  }
  for(var j=0;j<edges.y;j++){
    let e=vec4i(expr[at+edges.x+j]);let l=lines[e.x];let m=max(abs(l.x),abs(l.y));if(m<1e-12){continue;}
    let d=vec2f(l.y,-l.x)/m;let o=select(vec2f(0,-l.z/l.y),vec2f(-l.z/l.x,0),abs(l.x)>abs(l.y));
    if(e.z<0){
      let origin=base+o.x*u+o.y*v;let slope=d.x*u+d.y*v;var sum=0.;
      for(var k=0;k< -1-e.z;k++){
        let pair=vec4i(expr[at+e.w+k/2]);let ids=select(pair.xy,pair.zw,k%2!=0);
        let lo=windowEndpoint(at,ids.x,lines[max(ids.x,0)],o,d,uv,abs(l.x)>abs(l.y));
        let hi=windowEndpoint(at,ids.y,lines[max(ids.y,0)],o,d,uv,abs(l.x)>abs(l.y));
        sum+=windowArc(origin,slope,lo,hi,centerDirection,n);
      }
      total+=select(1.-weight,1.,j<regular)*select(-sum,sum,e.y==0);continue;
    }
    let own=at+e.z;var it=vec2f(-1,1);
    let ends=vec2i(expr[own].yz);
    let ownRoots=i32(expr[own].w);
    if(ownRoots>0){
      let pair=vec2i(expr[at+ownRoots].xy);
      it=vec2f(windowEndpoint(at,pair.x,lines[max(pair.x,0)],o,d,uv,abs(l.x)>abs(l.y)),
               windowEndpoint(at,pair.y,lines[max(pair.y,0)],o,d,uv,abs(l.x)>abs(l.y)));
    }else if(ends.x>0){
      let x=windowVertex(at+ends.x,uv,d,abs(l.x)>abs(l.y));
      let y=windowVertex(at+ends.y,uv,d,abs(l.x)>abs(l.y));
      it=vec2f(max(-1.,min(x,y)),min(1.,max(x,y)));
    }
    for(var k=0;k<i32(expr[own].x);k++){
      let i=i32(expr[own+1+k/4][k%4]);let c=lines[select(i,-1-i,i<0)];
      it=windowClip(it,c,o,d,i>=0 && dot(c.xy,l.xy)>0.);if(it.x>=it.y){break;}
    }
    if(it.x>=it.y){continue;}
    var holes:array<vec2f,32>;var count=0;let masks=at+e.w;
    let origin=base+o.x*u+o.y*v;let slope=d.x*u+d.y*v;var cursor=it.x;var sum=0.;
    let ordered=expr[masks].y>0.;
    for(var k=0;k<i32(expr[masks].x);k++){
      let mask=vec4i(expr[masks+k+1]);var r=it;
      if(mask.w>0){
        let pair=vec2i(expr[at+mask.w].xy);
        r=vec2f(windowEndpoint(at,pair.x,lines[max(pair.x,0)],o,d,uv,abs(l.x)>abs(l.y)),
                windowEndpoint(at,pair.y,lines[max(pair.y,0)],o,d,uv,abs(l.x)>abs(l.y)));
      }
      for(var h=0;h<mask.y;h++){
        let c=lines[i32(expr[at+mask.z+1+h/4][h%4])];let same=dot(c.xy,l.xy)>0.;
        r=windowClip(r,c,o,d,select(!same || mask.x<e.y,same,e.y==0));if(r.x>=r.y){break;}
      }
      if(ordered){
        if(r.y>r.x){sum+=windowArc(origin,slope,cursor,r.x,centerDirection,n);cursor=r.y;}
        continue;
      }
      if(r.y>r.x){var i=count;while(i>0 && holes[i-1].x>r.x){holes[i]=holes[i-1];i--;}holes[i]=r;count++;}
    }
    for(var k=0;k<count;k++){sum+=windowArc(origin,slope,cursor,holes[k].x,centerDirection,n);cursor=max(cursor,holes[k].y);}
    sum+=windowArc(origin,slope,cursor,it.y,centerDirection,n);total+=select(-sum,sum,e.y==0);
  }
  return max(0.,total*expr[at].z/(2.*pi));
}
fn windowTransmission(at:i32,p:vec3f,d:vec3f,end:f32)->vec3f{
  let header=vec2i(expr[at+2].xy);var depth=vec3f(0);
  for(var j=0;j<header.y;j++){let m=vec2i(expr[at+header.x+j].xy);let s=regionSpan(m.x,p,d,end);
    if(s.y>s.x){depth+=bank[m.x+2].xyz*occupiedLength(m.y,p,d,s);}
  }return exp(-depth);
}`;
