fn edgeGate(t:f32,h:f32,H:f32,L:f32)->f32{
 if(h<0||h>=H||t<=0||t>=L){return 0;}
 let e=min(t,L-t);return fall(h/H)*e*e/(e*e+4*h*h);
}
fn wedgePrimitive(c:f32,h:f32,x:f32)->vec2f{
 let a=h*c;let b=h*sqrt((1-c)*(1+c));let q=length(vec2f(b,x));let g=1.57079632679+atan2(a,q);
 return vec2f(atan2(x,h)+c*x/q*g,h*(1-c*c)*(log(length(vec2f(h,x)))-a*g/q))/6.28318530718;
}
fn poisson(lo:f32,hi:f32,h:f32,H:f32,cutoff:f32,c:f32)->vec2f{
 if(h<cutoff*H){
   if(lo>0||hi<=0){return vec2f(0);}
   return vec2f(1,-lo);
 }
 if(abs(c)>=1e-10){let m=(wedgePrimitive(c,h,hi)-wedgePrimitive(c,h,lo))*(2/(1+c));return vec2f(m.x,m.y-lo*m.x);}
 let mass=atan2((hi-lo)*h,h*h+lo*hi)/3.14159265359;
 return vec2f(mass,-lo*mass+h/6.28318530718*log((h*h+hi*hi)/(h*h+lo*lo)));
}
fn traceTerms(ls:u32,p:vec3f)->vec3f{
 var z=vec3f(0);
 for(var j=0u;j<u32(bank[ls].x);j++){
  let e=item(ls,j);let off=p-bank[e].xyz;let t=dot(off,bank[e+1].xyz);let h=max(0,dot(off,bank[e+2].xyz));
  let H=bank[e].w;let g=edgeGate(t,h,H,bank[e+1].w);if(g==0){continue;}
  let ptr=u32(bank[e+2].w);let m=bank[ptr];let spans=u32(m.x);var v=vec3f(0);
  for(var i=0u;i<u32(bank[spans].x);i++){
   let s=item(spans,i);let b=bank[s];let a=poisson(b.x-t,b.y-t,h,H,1e-12,bank[e+3].x);
   let fade=1/(1+(h/b.z)*(h/b.z));v+=g*(fade+(1-fade)*m.y)*(bank[s+1].xyz*a.x+(bank[s+2].xyz-bank[s+1].xyz)*(a.y/(b.y-b.x)));
  }
  if(m.z>0){let a=pow(vec3f(h/m.z),bank[ptr+1].xyz);v*=vec3f(fall(a.x),fall(a.y),fall(a.z));}z+=v;
 }return z;
}
fn ribbons(ls:u32,p:vec3f)->vec3f{
 var total=0.0;var complement=1.0;var rgb=vec3f(0);var count=0u;
 for(var j=0u;j<u32(bank[ls].x);j++){
  let e=item(ls,j);let off=p-bank[e].xyz;let t=dot(off,bank[e+1].xyz);let h=max(0,dot(off,bank[e+2].xyz));let H=bank[e].w;
  let g=edgeGate(t,h,H,bank[e+1].w);if(g==0){continue;}total+=g;complement*=1-g;count++;
  let ptr=u32(bank[e+2].w);let power=bank[ptr+1].xyz;let x=pow(vec3f(h/H),power);
  let knots=array<vec3f,4>(vec3f(0),pow(vec3f(.05),power),pow(vec3f(.33),power),vec3f(1));
  var c:array<vec3f,4>;
  for(var i=0u;i<4;i++){var v=vec3f(1);for(var l=0u;l<4;l++){if(l!=i){v*=(x-knots[l])/(knots[i]-knots[l]);}}c[i]=v;}
  let spans=u32(bank[ptr].x);var v=vec3f(0);
  for(var l=0u;l<u32(bank[spans].x);l++){
   let s=item(spans,l);let b=bank[s];let a=poisson(b.x-t,b.y-t,h,H,1e-13,bank[e+3].x);
   for(var i=0u;i<4;i++){let begin=bank[s+1+i].xyz;let end=bank[s+5+i].xyz;v+=c[i]*(a.x*begin+(end-begin)*(a.y/(b.y-b.x)));}
  }
  rgb+=g*bank[ptr+2].xyz*v;
 }if(count>1){rgb*=(1-complement)/total;}return rgb;
}
fn stripProfile(e:u32,s:u32,t:f32,h:f32,order:u32)->vec3f{
 let m=bank[s];let ls=u32(m.x);var v=vec3f(0);
 for(var i=0u;i<u32(bank[ls].x);i++){
  let q=bank[item(ls,i)];let u=(t-q.x)/max(1e-14*bank[e+1].w,h);let z=2*atan(u)/3.14159265359;
  let cosine=bank[e+3].x;let slope=cosine*u-q.y;
   let l=length(vec2f(sqrt(1-cosine*cosine)*length(vec2f(1,u)),slope));let mass=(atan2(1,-u)+cosine*atan2(1,q.y)+slope/l*atan2(l,-q.y*u-cosine))/6.28318530718;
  let co=u32(q.z);var a=vec3f(0);var b=vec3f(0);
  for(var j=i32(q.w)-1;j>0;j--){let c=2*z*a-b+bank[co+u32(j)].xyz;b=a;a=c;}
  let later=z*a-b+bank[co].xyz;
  v+=select(m.y,-m.y,i>0u)*(select(mass*bank[s+1].xyz,vec3f(0),order==2u)+select(later,vec3f(0),order==1u));
 }return v;
}
fn strips(ls:u32,p:vec3f)->vec3f{
 var rgb=vec3f(0);
 for(var j=0u;j<u32(bank[ls].x);j++){
  let e=item(ls,j);let off=p-bank[e].xyz;let t=dot(off,bank[e+1].xyz);let h=dot(off,bank[e+2].xyz);let H=bank[e].w;
  let g=edgeGate(t,max(0,h),H,bank[e+1].w);if(h< -1e-9||g==0){continue;}
  let ptr=u32(bank[e+2].w);let m=bank[ptr];let ss=u32(m.x);
  for(var i=0u;i<u32(bank[ss].x);i++){
   let s=item(ss,i);let c=bank[s];var sharp=vec3f(0);var broad=vec3f(0);
   if(m.y>0){
    let x=abs(t-bank[item(u32(c.x),0)].x)/(2*H);if(x>=1){continue;}
    sharp=fall(x)*stripProfile(e,s,t,h,1);broad=fall(x)*stripProfile(e,s,t,h,2);
   }else{
    let f=stripProfile(e,s,t,h,0);let b=stripProfile(e,s,t,length(vec2f(h,c.z)),0);
    if(c.w>0){sharp=f-stripProfile(e,s,t,max(1e-13*bank[e+1].w,3*h),0);broad=h/(.025*c.z+h)*(f-b);}
    else{sharp=f-b;broad=b;}
   }rgb+=g*(bank[ptr+1].xyz*sharp+bank[ptr+2].xyz*broad);
  }
 }return rgb;
}
fn spectrum(ptr:u32,xy:vec2f,p:vec3f,value:vec3f,exempt:vec3f)->vec3f{
 let s=bank[ptr];let cfg=vec4u(bank[ptr+1]);var m=0.0;
 if(cfg.z>0){let a=bank[cfg.z];let b=bank[cfg.z+1];let c=bank[cfg.z+2];let q=(a.xyz-p)/a.w;
  let u=dot(b.xyz,q);let v=dot(c.xyz,q);let w=b.w/a.w;let h=c.w/a.w;m=clamp(phi(u+w,v+h)-phi(u-w,v+h)-phi(u+w,v-h)+phi(u-w,v-h),0,1);}
 let d=max(vec2f(0),1-abs(xy))*s.xy;let dist=d.x*d.y/max(1e-30,length(d));let t=dist/(s.z+dist);
 let g=t*t*(3-2*t)*s.w*select(1.0,1-m*m,bank[ptr+2].x!=0);if(g==0){return value;}
 var z=xy;if(cfg.w!=0){z=2*asin(clamp(xy,vec2f(-1),vec2f(1)))/3.14159265359;}
 var ab:array<vec2f,17>;ab[0]=vec2f(1);ab[1]=z;for(var k=2u;k<=cfg.x;k++){ab[k]=2*z*ab[k-1]-ab[k-2];}
 var i=cfg.y;var sum=vec3f(0);
 for(var n=0u;n<=cfg.x;n++){for(var k=0u;k<=n;k++){sum+=ab[k].x*ab[n-k].y*bank[i].xyz;i++;}}
 if(cfg.z!=0){for(var n=0u;n<=3;n++){for(var k=0u;k<=n;k++){sum+=m*ab[k].x*ab[n-k].y*bank[i].xyz;i++;}}}
 return value+g*(sum-value+exempt);
}
fn dilation(ls:u32,xy:vec2f)->vec3f{
 let bins=bin(ls,xy);var rgb=vec3f(0);let z=clamp((1-xy*xy)/.035,vec2f(0),vec2f(1));let edge=z*z*z*(10+z*(-15+6*z));
 let pos=array<f32,4>(-1,-.3,.3,1);
 for(var j=0u;j<u32(bank[bins].x);j++){let id=item(bins,j);let a=bank[id];let law=bank[id+2];let uv=select(xy,xy.yx,law.x!=0);
  let s=(uv.x-a.x)/a.z;let t=(uv.y-a.y)/a.w;if(abs(t)>=4||abs(s)>=4.4){continue;}
  let v=select(vec4f(.3,-1,1,-.3),vec4f(.5,-.5,-.5,.5),law.y!=0);var total=0.0;
  for(var i=0u;i<4;i++){let d=(s-pos[i])/.85;let r=d*d+t*t;if(r<16){total+=v[i]*pow(1-r/16,3)/((1+r)*(1+r));}}
  rgb+=total*bank[id+1].xyz;
 }return edge.x*edge.y*rgb;
}
fn meanCheb(m:f32,a:f32)->vec4f{
 let v=a*a/3;return vec4f(1,m,2*(m*m+v)-1,m*(4*m*m+12*v-3));
}
fn boxMean(ptr:u32,x:vec2f)->array<vec3f,2>{
 let m=bank[ptr];let h=m.xy;
 let d=max(0,min((1-abs(x.x))/(8*h.x),(1-abs(x.y))/(8*h.y)));
 var r=1.0;if(m.z>0){r=max(.0625,pow(1-d/length(vec2f(1,d)),m.z));}
 // Relative coordinates preserve a narrow area even when a bound is near one.
 let lo=max(-1-x,-r*h);let hi=min(1-x,r*h);let area=(hi.x-lo.x)*(hi.y-lo.y);
 let ls=bin(u32(m.w),x);var values:array<vec3f,2>;
 for(var j=0u;j<u32(bank[ls].x);j++){
   let id=item(ls,j);let b=bank[id];let a=max(b.xz-x,lo);let c=min(b.yw-x,hi);if(any(a>=c)){continue;}
   let span=b.yw-b.xz;let y=((x-b.xz)+(x-b.yw)+a+c)/span;let radius=(c-a)/span;
   let U=meanCheb(y.x,radius.x);let V=meanCheb(y.y,radius.y);
   let mass=(c.x-a.x)*(c.y-a.y)/area;let cfg=vec2u(bank[id+1].xy);let ex=u32(bank[id+2].y);
   for(var i=0u;i<=cfg.y;i++){for(var k=0u;k<=cfg.y;k++){let p=i*(cfg.y+1)+k;let f=mass*U[i]*V[k];
     values[0]+=f*bank[cfg.x+p].xyz;if(ex>0){values[1]+=f*bank[ex+p].xyz;}
   }}
 }return values;
}

// Independent finite cap fields on a sheet combine with their union weight.
fn capMap(t:f32,a:f32,scale:f32,width:f32)->f32{
 return .35*t/width+.65*(atan((t-a)/scale)+atan((t+a)/scale))/3.14159265359;
}
fn capValue(ls:u32,p:vec3f)->vec3f{
 var rgb=vec3f(0);var none=1.0;var total=0.0;
 for(var j=0u;j<u32(bank[ls].x);j++){
   let c=item(ls,j);let mid=bank[c];let axis=bank[c+1];let e=bank[c+2];let f=bank[c+3];
   let q=p-mid.xyz;let s=max(0,dot(q,e.xyz));if(s>=mid.w){continue;}
   let t=dot(q,axis.xyz);let h=s+f.x;let width=4*axis.w+5*e.w+2*h;
   let scale=.08*e.w+h+sqrt(h*(h+2*e.w));var lo=-width;var hi=width;
   for(var k=0u;k<2;k++){let v=bank[c+4+k];let off=v.x+v.y*s;
     if(abs(v.z)<1e-11){if(abs(off)>1+1e-9){hi=lo;}continue;}
     let a=(-1-off)/v.z;let b=(1-off)/v.z;lo=max(lo,min(a,b));hi=min(hi,max(a,b));}
   if(hi<=lo||t<lo-1e-10||t>hi+1e-10){continue;}
   let w=fall((s/mid.w-.5)*2)*fall((abs(t)/width-.55)/.45);if(w==0){continue;}
   let L=capMap(lo,axis.w,scale,width);let H=capMap(hi,axis.w,scale,width);
   let U=2*log(1+sqrt(s/e.w))/log(1+sqrt(mid.w/e.w))-1;
   let V=2*(capMap(t,axis.w,scale,width)-L)/(H-L)-1;
   var value=vec3f(0);var a0=1.0;var a1=U;var id=u32(f.w);
   for(var i=0u;i<=u32(f.y);i++){
     var b0=1.0;var b1=V;for(var k=0u;k<=u32(f.z);k++){
       value+=a0*b0*bank[id].xyz;id++;
       let b2=2*V*b1-b0;b0=b1;b1=b2;
     }let a2=2*U*a1-a0;a0=a1;a1=a2;
   }
   rgb+=w*value;none*=1-w;total+=w;
 }
 if(total==0){return vec3f(0);}return rgb*((1-none)/total);
}
