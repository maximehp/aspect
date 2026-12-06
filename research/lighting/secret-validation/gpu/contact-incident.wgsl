// All addresses in this table are relative to its first record.
// Decode sign, exponent and three exactly representable mantissa chunks. Keep
// the binary64 exponent separate until both displacements share a scale.
fn incidentDigits(key:vec4u)->vec4f{
 let positive=key.x>=32768u;
 let raw=select(key^vec4u(65535u),key^vec4u(32768u,0u,0u,0u),positive);
 let exponent=(raw.x>>4u)&2047u;
 let leading=((raw.x&15u)<<16u)|raw.y;
 let sign=select(-1.0,1.0,positive);
 let digits=vec3f(f32(leading+select(0u,1048576u,exponent!=0u)),f32(raw.z),f32(raw.w));
 return vec4f(digits*sign,f32(max(exponent,1u))-1075);
}
fn incidentCut(root:u32,cutIndex:u32,keys:PointKey)->vec3f{
 let h=bank[root+cutIndex];let key=keys.axis[u32(h.x)];let cut=vec4u(bank[root+cutIndex+1u]);
 if(any(keys.axis[u32(h.w)]!=vec4u(bank[root+cutIndex+4u])) ||
    below(key,vec4u(bank[root+cutIndex+2u])) || below(vec4u(bank[root+cutIndex+3u]),key)){return vec3f(0);}
 let a=incidentDigits(key);let b=incidentDigits(cut);let exponent=max(a.w,b.w);
 let digits=a.xyz*exp2(max(-126.0,a.w-exponent))-b.xyz*exp2(max(-126.0,b.w-exponent));
 let delta=(digits.x*65536.0+digits.y)*65536.0+digits.z;
 return vec3f(delta*h.y,1,exponent);
}
fn incidentTerm(base:u32,i:u32,mixRGB:vec3f)->vec3f{
 let black=bank[base+2u*i].xyz;let neutral=bank[base+2u*i+1u].xyz;
 return black+mixRGB*(neutral-black);
}
fn incidentPrimitive(base:u32,x:f32,t:vec3f)->vec3f{
 let p2=(3*x*x-1)*.5;let p3=(5*x*x-3)*x*.5;let p4=((35*x*x-30)*x*x+3)*.125;
 return (x+1)*incidentTerm(base,0u,t)+(p2-1)/3*incidentTerm(base,1u,t)+
    (p3-x)/5*incidentTerm(base,2u,t)+(p4-p2)/7*incidentTerm(base,3u,t);
}
fn incidentSector(root:u32,base:u32,j:u32,a:f32,b:f32,delta:vec2f,t:vec3f)->vec3f{
 let tau=6.283185307179586;let phi=(a+b)*.5;let r=vec2f(cos(phi),sin(phi));let mass=(b-a)/tau;
 for(var h=0u;h<2u;h++){
   let v=1u-h;
   if(delta[h]>0 && r[h]<0 && delta[v]*(-r[h])+delta[h]*r[v]<=0){
     return mass*incidentTerm(root+u32(bank[base].z),h,t);
   }
 }
 let start=root+u32(bank[base].w)+8u*j;
 return (incidentPrimitive(start,32*b/tau-2*f32(j)-1,t)-incidentPrimitive(start,32*a/tau-2*f32(j)-1,t))/32;
}
fn incidentLine(base:u32,x:f32,t:vec3f)->vec3f{
 let p2=(3*x*x-1)*.5;let p3=(5*x*x-3)*x*.5;let p4=((35*x*x-30)*x*x+3)*.125;
 return incidentTerm(base,0u,t)+x*incidentTerm(base,1u,t)+p2*incidentTerm(base,2u,t)+p3*incidentTerm(base,3u,t)+p4*incidentTerm(base,4u,t);
}
fn limitingIncident(root:u32,id:u32,p:vec3f,n:vec3f,keys:PointKey)->vec4f{
 if(root==0u || id!=u32(bank[root].x)){return vec4f(0);}
 let rho=shapes[id].color.xyz;let t=rho/bank[root+1u].xyz;
 let tau=6.283185307179586;
 for(var j=0u;j<u32(bank[root].z);j++){
   let v=root+u32(bank[root+u32(bank[root+3u].x)+j].x);
   let header=vec4u(bank[v]);let c1=incidentCut(root,header.x,keys);let c2=incidentCut(root,header.y,keys);
   if(c1.y==0 || c2.y==0){continue;}
   let e=bank[root+header.x];
   if(n[u32(e.w)]*bank[v+1u].x<=0){continue;}
   let exponent=max(select(-1200.0,c1.z,c1.x!=0),select(-1200.0,c2.z,c2.x!=0));
   let d=vec2f(c1.x,c2.x)*exp2(clamp(vec2f(c1.z,c2.z)-exponent,vec2f(-100),vec2f(0)));if(all(d<vec2f(0))){return vec4f(0,0,0,1);}
   var angle=0.0;
   if(any(d!=vec2f(0))){let scaled=d/max(abs(d.x),abs(d.y));angle=atan2(-scaled.y,-scaled.x);if(angle<0){angle+=tau;}}
   var sum=vec3f(0);
   for(var s=0u;s<16u;s++){
      let lo=f32(s)*tau/16;let hi=f32(s+1u)*tau/16;let mid=clamp(angle,lo,hi);
      if(lo<mid){sum+=incidentSector(root,v,s,lo,mid,d,t);}
      if(mid<hi){sum+=incidentSector(root,v,s,mid,hi,d,t);}
   }
   return vec4f(max(vec3f(0),sum)*rho,1);
 }
 for(var j=0u;j<u32(bank[root].y);j++){
    let e=root+u32(bank[root+u32(bank[root+2u].x)+j].x);
    let h=vec4u(bank[e]);let delta=incidentCut(root,h.x,keys);
    if(delta.y==0 || n[u32(bank[root+h.x].w)]*bank[e+1u].z<=0){continue;}
    let key=keys.axis[h.w];if(!below(vec4u(bank[e+2u]),key)||!below(key,vec4u(bank[e+3u]))){continue;}
    if(delta.x<0){return vec4f(0,0,0,1);}
    let x=(p[h.w]-bank[e+1u].x)*bank[e+1u].y-1;
    var total=incidentLine(root+h.y,x,t);
    if(delta.x>0){total+=.5*incidentLine(root+h.z,x,t);}
    return vec4f(rho*max(vec3f(0),total),1);
 }
 return vec4f(0);
}
