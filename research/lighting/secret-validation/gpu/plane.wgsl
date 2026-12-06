@group(0) @binding(2) var<storage,read> bank:array<vec4f>;
fn item(ls:u32,j:u32)->u32{return u32(bank[ls+1+j/4][j%4]);}
fn bin(ls:u32,xy:vec2f)->u32{
  let c=vec2u(clamp(floor(8*(xy+1)),vec2f(0),vec2f(15)));
  return item(ls,16*c.x+c.y);
}
fn contains(b:vec4f,x:vec2f)->bool{return x.x>=b.x&&x.x<=b.y&&x.y>=b.z&&x.y<=b.w;}
fn coord(b:vec4f,x:vec2f)->vec2f{return (2*x-b.xz-b.yw)/(b.yw-b.xz);}
fn basis(x:f32)->vec4f{return vec4f(1,x,2*x*x-1,x*(4*x*x-3));}
fn polynomial(i:u32,uv:vec2f,deg:u32)->vec3f{
  // Rounded objects can carry higher-degree material charts. Generate
  // every requested Chebyshev term before multiplying its coefficient.
  if(deg>3){
    var z=vec3f(0);var u=1.0;var up=uv.x;
    for(var j=0u;j<=deg;j++){
      var v=1.0;var vp=uv.y;
      for(var l=0u;l<=deg;l++){
        z+=u*v*bank[i+j*(deg+1)+l].xyz;
        let next=2*uv.y*vp-v;v=vp;vp=next;
      }
      let next=2*uv.x*up-u;u=up;up=next;
    }
    return z;
  }
  let a=basis(uv.x);let b=basis(uv.y);var z=vec3f(0);
  for(var j=0u;j<=deg;j++){for(var l=0u;l<=deg;l++){z+=a[j]*b[l]*bank[i+j*(deg+1)+l].xyz;}}
  return z;
}
fn fall(a:f32)->f32{let x=clamp(a,0,1);let e=1-x;return e*e*e*(1+3*x+6*x*x);}
fn phi(x:f32,y:f32)->f32{
  let a=length(vec2f(1,x));let b=length(vec2f(1,y));
  return (x/a*atan(y/a)+y/b*atan(x/b))/6.28318530718;
}
fn slice(a:f32,b:f32,q:f32)->f32{let h=length(vec2f(1,q));return (atan(b/h)-atan(a/h))/h;}
fn aperture(i:u32,x:vec2f)->vec3f{
  let a=bank[i];let b=bank[i+1];let v=vec3f(1,x);let u=dot(a.xyz,v);let w=dot(b.xyz,v);
  let l=u-a.w;let r=u+a.w;let d=w-b.w;let t=w+b.w;
  return vec3f(phi(r,t)-phi(l,t)-phi(r,d)+phi(l,d),
    (slice(d,t,l)-slice(d,t,r))/6.28318530718,(slice(l,r,d)-slice(l,r,t))/6.28318530718);
}
fn donor(g:u32,x:vec2f)->vec3f{
  let uv=coord(bank[g],x);let spec=vec3u(bank[g+2].xyz);
  var z=vec3f(0);
  if(spec.y>0){
    let s=vec3u(bank[spec.y].xyz);let m=aperture(s.x,x).x;
    let residual=m-polynomial(s.y,uv,3).x;var scale=vec3f(1);
    if(s.z>0){let e=1-m;let a=pow(e,8);let b=8*m*pow(e,7);let d=8*e*pow(m,7);let f=pow(m,8);
      scale-=a*bank[s.z].xyz+b*bank[s.z+1].xyz+(1-a-b-d-f)*bank[s.z+2].xyz+d*bank[s.z+3].xyz+f*bank[s.z+4].xyz;}
    z+=residual*scale*bank[spec.y+1].xyz;
  }
  if(spec.z>0){let s=vec2u(bank[spec.z].xy);let m=aperture(s.x,x);
    z+=polynomial(s.y,uv,3)+m.x*bank[s.y+16].xyz+m.y*bank[s.y+17].xyz+m.z*bank[s.y+18].xyz;}
  return z;
}
fn cross2(u:vec2f,v:vec2f)->f32{return u.x*v.y-u.y*v.x;}
fn radialSide(edge:vec4f,d:vec2f)->f32{if(edge.w==0){return edge.x;}return edge.x/dot(edge.yz,d);}
fn polarCoordinates(j:u32,p:vec2f)->vec3f{
 let rec=bank[j];let local=p-rec.xy;let m=bank[j+1];let xy=vec2f(dot(m.xy,local),dot(m.zw,local));
 let r=length(xy);var t=atan2(xy.y,xy.x);if(xy.x==0){t=sign(xy.y)*1.57079632679;}
 if(t<0){t+=6.28318530718;}if(r<2e-12){t=(rec.z+rec.w)*.5;}
 if(t<rec.z-2e-12){t+=6.28318530718;}if(t<rec.z-2e-12||t>rec.w+2e-12){return vec3f(0);}
 let theta=clamp(t,rec.z,rec.w);let dir=vec2f(cos(theta),sin(theta));
 let lo=radialSide(bank[j+2],dir);let hi=radialSide(bank[j+3],dir);
 let tol=3.552714e-15*max(1,max(r,max(abs(lo),abs(hi))));if(r<lo-tol||r>hi+tol){return vec3f(0);}
 var v=.5;if(hi-lo>2e-12){v=(r-lo)/(hi-lo);}
 let warp=bank[j+5].x;
 if(warp<0){v=sqrt(max(0,v));}else if(warp>0){v=1-sqrt(max(0,1-v));}
 let base=vec2f(2*(theta-rec.z)/(rec.w-rec.z)-1,2*v-1);
 let uv=coord(bank[j+4],base);return vec3f(clamp(uv,vec2f(-1),vec2f(1)),f32(all(abs(uv)<=vec2f(1+1e-9))));
}
fn inChart(i:u32,p:vec2f)->bool{
 if(!contains(bank[i],p)){return false;}let polar=u32(bank[i+2].w);if(polar!=0){return polarCoordinates(polar,p).z!=0;}let q=u32(bank[i+2].x);if(q==0){return true;}
 for(var j=0u;j<4;j++){let a=bank[q+j].xy;let edge=bank[q+(j+1)%4].xy-a;
   if(cross2(edge,p-a)<-2e-13*length(edge)){return false;}
 }return true;
}
fn chartCoordinates(i:u32,p:vec2f)->vec2f{
 let polar=u32(bank[i+2].w);if(polar!=0){return polarCoordinates(polar,p).xy;}let j=u32(bank[i+2].x);if(j==0){return coord(bank[i],p);}
 let a=bank[j].xy;let b=bank[j+1].xy-a;let c=bank[j+3].xy-a;let d=bank[j+2].xy-bank[j+3].xy-b;let q=p-a;
 let A=cross2(b,d);let B=cross2(b,c)-cross2(q,d);let C=-cross2(q,c);let root=sqrt(max(0,B*B-4*A*C));
 var u=0.0;if(B>=0){u=-2*C/(B+root);}else{u=(-B+root)/(2*A);}
 let axis=c+u*d;let v=dot(q-u*b,axis)/dot(axis,axis);
 return clamp(2*vec2f(u,v)-1,vec2f(-1),vec2f(1));
}
fn curvatureGain(c:u32,x:vec2f,p:vec3f)->vec3f{
 let ls=u32(bank[c+2].z);if(ls==0){return vec3f(1);}
 let uv=chartCoordinates(c,x);let fourth=(uv*uv)*(uv*uv);let gate=(1-fourth.x*fourth.x)*(1-fourth.y*fourth.y);
 let u=basis(uv.x);let v=basis(uv.y);var total=0.0;var gain=vec3f(0);
 for(var j=0u;j<u32(bank[ls].x);j++){
   let spec=item(ls,j);let face=u32(bank[spec].x);let n=bank[face].xyz;let count=u32(bank[face].w);
   var area=0.0;
   for(var k=0u;k<count;k++){
     let a=bank[face+1+k].xyz-p;let b=bank[face+1+(k+1)%count].xyz-p;
     let axis=cross(a,b);let len=length(axis);if(len>0){area+=dot(n,axis)*atan2(len,dot(a,b))/len;}
   }
   let mass=abs(area)/6.28318530718;var old=0.0;
   for(var k=0u;k<4;k++){old+=u[k]*dot(bank[spec+1+k],v);}
   old=max(0,old);let delta=gate*(mass-old)/(mass+old+bank[spec+1].x);
   total+=abs(delta);gain+=delta*bank[spec].yzw;
 }return max(vec3f(0),1+gain/max(1,total));
}
fn patchValue(id:u32,x:vec2f)->vec3f{
  let s=vec2u(bank[id+1].xy);return polynomial(s.x,chartCoordinates(id,x),s.y);
}
fn spline(t:f32)->vec4f{
  let a=1-t;let t2=t*t;let t3=t2*t;
  return vec4f(a*a*a,4-6*t2+3*t3,1+3*t+3*t2-3*t3,t3)/6;
}
fn materialWave(id:u32,x:vec2f)->vec3f{
  let w=bank[id];let ls=bin(u32(w.x),x);let depth=w.y;let b=4*depth;
  var z=vec3f(0);
  for(var j=0u;j<u32(bank[ls].x);j++){
    let ptr=item(ls,j);let a=bank[ptr];let c=bank[ptr+1];let co=u32(c.y);
    let uv=select(x,x.yx,c.x!=0);let s=(uv.x-a.x)/a.z;let t=(uv.y-a.y)/a.w;
    let u=s/(4*b);if(abs(u)>=1||abs(t)>=1){continue;}
    let n=length(vec2f(s,depth));let f=length(vec2f(s,b));let gate=pow((1-u*u)*(1-t*t),3);
    let odd=gate*s*(b*b-depth*depth)/(n*f*(n+f));let even=gate*(b+depth)/(n+f);
    z+=odd*(bank[co].xyz+t*bank[co+1].xyz)+even*(bank[co+2].xyz+t*bank[co+3].xyz);
  }
  let n=u32(w.z);if(n>0){
    let s=clamp((x+1)*w.z/2,vec2f(0),vec2f(w.z));let k=min(vec2u(s),vec2u(n-1));
    let t=s-vec2f(k);let a=spline(t.x);let b0=spline(t.y);
    let e=clamp(min(1-abs(x.x),1-abs(x.y))*w.z,0,1);let gate=e*e*(3-2*e);
    for(var i=0u;i<4u;i++){for(var j=0u;j<4u;j++){
      z+=gate*a[i]*b0[j]*bank[u32(w.w)+(k.x+i)*(n+3)+k.y+j].xyz;
    }}
  }
  return z;
}
fn livePolygon(ls:u32,x:vec2f)->bool{
  for(var j=0u;j<u32(bank[ls].x);j++){
    let poly=item(ls,j);let count=u32(bank[poly].x);var pos=false;var neg=false;
    for(var k=0u;k<count;k++){let a=bank[poly+1+k].xy;let b=bank[poly+1+(k+1)%count].xy;
      let v=b-a;let t=x-a;let h=v.x*t.y-v.y*t.x;pos=pos||h>1e-13;neg=neg||h< -1e-13;
    }if(!(pos&&neg)){return false;}
  }return true;
}
// Exact ordered comparisons for supplied binary64 positions. Camera hits enter
// with the ordered key of their computed binary32 coordinate.
struct PointKey {axis:array<vec4u,3>}
fn floatKey(x:f32)->vec4u{
 let raw=bitcast<u32>(x);var signBit=raw>>31;let exp=(raw>>23)&255;let fraction=raw&0x7fffff;
 var high=0u;var low=0u;
 if(exp>0){high=((exp+896)<<20)|(fraction>>3);low=fraction<<29;}
 else if(fraction>0){let sh=countLeadingZeros(fraction)-8;let m=fraction<<sh;high=((897-sh)<<20)|((m&0x7fffff)>>3);low=m<<29;}
 else {signBit=0;}
 if(signBit>0){high=~(high|0x80000000);low=~low;}else{high=high|0x80000000;}
 return vec4u(high>>16,high&65535,low>>16,low&65535);
}
fn roundedKey(x:vec3f)->PointKey{return PointKey(array<vec4u,3>(floatKey(x.x),floatKey(x.y),floatKey(x.z)));}
fn below(a:vec4u,b:vec4u)->bool{
 for(var i=0u;i<4;i++){if(a[i]!=b[i]){return a[i]<b[i];}}return false;
}
fn orderedAt(base:u32,k:vec4u)->u32{
 var a=0u;var b=u32(bank[base].x);
 while(a<b){let m=(a+b)/2;if(below(k,vec4u(bank[base+1+2*m]))){b=m;}else{a=m+1;}}
 if(a==0){return 0;}return u32(bank[base+2*a].x);
}
fn contactGain(ls:u32,p:vec3f,pLow:vec3f,keys:PointKey)->vec3f{
 var z=vec3f(0);var mass=0.0;
 for(var j=0u;j<u32(bank[ls].x);j++){
   let e=item(ls,j);let o=bank[e];let a=bank[e+1];let originLow=bank[e+11];let d=(p-o.xyz)+(pLow-originLow.xyz);
   let t=dot(d,a.xyz);let h=dot(d,bank[e+2].xyz);
   if(h<0||h>=o.w){continue;}
   var end=min(t,a.w-t);
   if(originLow.w>0){
     let axis=u32(originLow.w)-1;let key=keys.axis[axis];
     if(below(key,vec4u(bank[e+12]))||!below(key,vec4u(bank[e+13]))){continue;}
     let far=bank[e+14];let toEnd=((far.x-p[axis])+(far.y-pLow[axis]))*a[axis];
     end=max(0,min(t,toEnd));
   }else if(t<=0||t>=a.w){continue;}
   let spec=bank[e+10];let ls=u32(spec.w);var H=o.w;
   for(var k=0u;k<u32(bank[ls].x);k++){
     let r=item(ls,k);let head=bank[r];var seg=r+1u;
     for(var l=1u;l<u32(head.y)&&t>bank[seg].y;l++){seg+=2u;}
     let d=t-bank[seg].x;let coef=bank[seg+1];let minD=coef.x+d*(coef.y+d*coef.z);
     if(minD<(H+head.x)*(H+head.x)){H=max(0,sqrt(max(0,minD))-head.x);}
   }
   if(h>=H){continue;}let v=h/H;var weight=fall(v);if(h!=0){weight*=end*end/(end*end+4*h*h); }var axial=t/a.w;
   if(spec.y>spec.x){
     if(h==0){if(t<spec.x||t>spec.y){continue;}axial=(t-spec.x)/(spec.y-spec.x);if(t==spec.x||t==spec.y){weight*=.5;}}
     else{let sub=wedgePrimitive(spec.z,h,spec.y-t)-wedgePrimitive(spec.z,h,spec.x-t);
       let full=wedgePrimitive(spec.z,h,a.w-t).x-wedgePrimitive(spec.z,h,-t).x;if(sub.x<=0||full<=0){continue;}
       weight*=min(1,sub.x/full);axial=clamp((sub.y/sub.x+t-spec.x)/(spec.y-spec.x),0,1);}
   }
   let r=pow(vec3f(v),bank[e+3].xyz);let q=1-r;
   let start=bank[e+4].xyz*q*q+bank[e+5].xyz*2*q*r+bank[e+6].xyz*r*r;
   let stop=bank[e+7].xyz*q*q+bank[e+8].xyz*2*q*r+bank[e+9].xyz*r*r;
   mass+=weight;z+=weight*mix(start,stop,axial);
 }return vec3f(1)+z/max(mass,1.0);
}
// Alpha is completion status for the parity audit. A missing active law
// prevents this surface from being counted as a complete port.
fn original(id:i32,p:vec3f,n:vec3f,keys:PointKey,pLow:vec3f)->vec4f{
  let s=shapes[u32(id)+u32(bank[0].z)];if(s.center.w!=0){return solidValue(id,p,n,pLow);}
  let rel=p-s.center.xyz;var x=vec2f(dot(rel,s.u.xyz),dot(rel,s.v.xyz));
  let q=1u+4u*(2u*u32(id)+u32(dot(s.n.xyz,n)<=0));
  let hdr=vec4u(bank[q]);let laws=vec4u(bank[q+1]);var status=select(-2.0,1.0,laws.z==0);
  let charts=bin(hdr.x,x);var c=0u;
  let opt=vec4u(bank[q+2]);
  for(var oi=0u;oi<u32(bank[opt.w].x);oi++){
    let body=shapes[item(opt.w,oi)+u32(bank[0].z)];let delta=p-body.center.xyz;
    if(dot(delta,delta)<body.halfSize.w*body.halfSize.w*(1-3e-13)){return vec4f(0);}
  }
  if(opt.x>0){let sel=vec3u(bank[opt.x].xyz);let col=orderedAt(sel.z,keys.axis[sel.x]);if(col>0){c=orderedAt(col,keys.axis[sel.y]);}
    if(c==0){return vec4f(0,0,0,0);}
  }else{
  for(var j=0u;j<u32(bank[charts].x);j++){let i=item(charts,j);if(inChart(i,x)){c=i;break;}}
  if(c==0u){
    let extent=u32(bank[q+3].w);
    if(extent!=0){
      let axis=vec2u(bank[extent].xy);
      let u=keys.axis[axis.x];let v=keys.axis[axis.y];
      if(!below(u,vec4u(bank[extent+1]))&&below(u,vec4u(bank[extent+2]))&&
         !below(v,vec4u(bank[extent+3]))&&below(v,vec4u(bank[extent+4]))){
        x=clamp(x,vec2f(-1),vec2f(1));
        for(var j=0u;j<u32(bank[charts].x);j++){let i=item(charts,j);if(inChart(i,x)){c=i;break;}}
      }
    }
    if(c==0u){return vec4f(0,0,0,-1);}
  }}
  if(bank[c+1].z!=0 || (opt.x==0 && !livePolygon(laws.w,x))){return vec4f(0,0,0,min(0.0,status));}

  let terms=vec4u(bank[laws.x]);let extra=vec3u(bank[laws.x+1].xyz);
  var rgb=vec3f(0);var exempt=vec3f(0);var count=0u;var last=0u;
  if(bank[c+1].w==0){rgb=patchValue(c,x);let ex=u32(bank[c+2].y);if(ex>0){exempt=polynomial(ex,chartCoordinates(c,x),u32(bank[c+1].y));}}else{
    var width=vec2f(1);if(hdr.z>0){
      let a=bank[hdr.z];let b=bank[hdr.z+1];let m=bank[hdr.z+2];let v=vec3f(1,x);
      let off=max(vec2f(0),abs(vec2f(dot(a.xyz,v),dot(b.xyz,v)))-vec2f(a.w,b.w));
      width=m.xy*(m.z*length(vec3f(1,off))/sqrt(31.0));}
    let gs=bin(hdr.y,x);var mass=0.0;
    for(var j=0u;j<u32(bank[gs].x);j++){
      let g=item(gs,j);let b=bank[g];var w=bank[g+1];
      if(hdr.z>0){let ratio=w/width.xxyy;w/=sqrt(sqrt(1+ratio*ratio*ratio*ratio));}
      let weight=fall(max((b.x-x.x)/w.x,(x.x-b.y)/w.y))*fall(max((b.z-x.y)/w.z,(x.y-b.w)/w.w));
      if(weight==0){continue;}
      let local=clamp(x,b.xz,b.yw);let ps=u32(bank[g+2].x);var part=0u;
      for(var k=0u;k<u32(bank[ps].x);k++){let e=item(ps,k);if(contains(bank[e],local)){part=e;break;}}
      if(part==0){status=-3;continue;}rgb+=weight*(patchValue(part,x)+donor(g,x));let ex=u32(bank[part+2].y);if(ex>0){exempt+=weight*polynomial(ex,coord(bank[part],x),u32(bank[part+1].y));}mass+=weight;count++;last=part;
    }
    if(mass==0){return vec4f(0,0,0,-4);}rgb/=mass;exempt/=mass;
  }
  if(extra.z!=0 && (count==0u || (count==1u && last==c))){
    let averaged=boxMean(extra.z,x);
    // A singleton overlap falls back to the box stencil in the CPU reader.
    // Current native box-mean sides have no aperture attachment.
    rgb=averaged[0];exempt=averaged[1];
  }
  if(terms.y!=0){rgb+=traceTerms(terms.y,p);}if(terms.z!=0){rgb+=strips(terms.z,p);}
  if(terms.x!=0){rgb+=ribbons(terms.x,p);}
  let capList=u32(bank[laws.x+1].w);if(capList!=0){rgb+=capValue(capList,p);}
  if(extra.x!=0){rgb=spectrum(extra.x,x,p,rgb,exempt);}
  if(terms.w!=0){rgb+=strips(terms.w,p);}
  if(laws.y>0){rgb+=materialWave(laws.y,x);}
  if(extra.y>0){rgb+=dilation(extra.y,x);}
  rgb*=contactGain(opt.y,p,pLow,keys);let m=bank[hdr.w];let neg=max(-rgb,vec3f(0));let peak=max(neg.x,max(neg.y,neg.z));
  let minus=select(neg,sqrt(neg*peak),m.w!=0)*bank[hdr.w+1].xyz;
  return vec4f((max(rgb,vec3f(0))*m.xyz+minus)*curvatureGain(c,x,p),status);
}

fn reflected(id:i32,p:vec3f,n:vec3f,keys:PointKey,pLow:vec3f)->vec4f{
 let r=original(id,p,n,keys,pLow);let s=shapes[u32(id)+u32(bank[0].z)];
 if(s.center.w!=0){return r;}
 let q=1u+4u*(2u*u32(id)+u32(dot(s.n.xyz,n)<0));let ls=u32(bank[q+2].z);
 for(var j=0u;j<u32(bank[ls].x);j++){
   let e=item(ls,j);let a=vec4u(bank[e]);
   let u=keys.axis[a.x];
   if(any(keys.axis[a.y]!=vec4u(bank[e+2]))||any(keys.axis[a.z]!=vec4u(bank[e+3]))||
       !below(vec4u(bank[e+4]),u)||!below(u,vec4u(bank[e+5]))){continue;}
   let m=shapes[a.w+u32(bank[0].z)].n.xyz*bank[e+1].x;let d=original(i32(a.w),p,m,keys,pLow);
   var wall=d.xyz;if(d.w!=0){wall+=direct(i32(a.w),p,m,true,keys);}
   return vec4f(max(vec3f(0),r.xyz-0.5*s.color.xyz*wall),select(select(1.0,r.w,r.w<0),d.w-100,d.w<0));
 }return r;
}
