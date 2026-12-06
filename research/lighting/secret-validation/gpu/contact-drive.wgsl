// Finite-polygon cosine flux and blocker bounds for a withdrawn direct drive.
fn driveSide(face:u32,p:vec3f,low:vec3f,keys:PointKey)->i32{
 let h=bank[face];let q=vec4f(p,1);let z=dot(h,q);
 if(abs(z)>2e-6*dot(abs(h),abs(q))){return select(-1,1,z>0);}
 return affineSign(u32(bank[face+2].y),q,keys);
}
// Recover a rational vertex minus the supplied material coordinate when rounding
// the coordinates to binary32 (or even two words) would erase the separation.
fn driveDifference(at:u32,key:vec4u,ordinary:f32)->f32{
 let cut=vec4u(bank[at]);let tail=bank[at+1].x;
 if(all(cut==key)){return tail;}
 let neg=cut.x<32768u;if(neg!=(key.x<32768u)){return ordinary;}
 var h=vec2u((cut.x<<16)|cut.y,(key.x<<16)|key.y);
 var l=vec2u((cut.z<<16)|cut.w,(key.z<<16)|key.w);
 if(neg){h=~h;l=~l;}
 let be=(h>>vec2u(20))&vec2u(2047);
 let e=vec2i(max(be,vec2u(1)));let m=min(e.x,e.y);
 if(abs(e.x-e.y)>1 || m<950 || m>1147){return ordinary;}
 let factor=vec2i(1)<<vec2u(e-vec2i(m));
 let top=vec2i((h&vec2u(1048575))|select(vec2u(0),vec2u(1048576),be!=vec2u(0)))*factor;
 let mid=vec2i(l>>vec2u(16))*factor;let bot=vec2i(l&vec2u(65535))*factor;
 let diff=(f32(top.x-top.y)*65536+f32(mid.x-mid.y))*65536+f32(bot.x-bot.y);
 return select(diff,-diff,neg)*exp2(f32(m-1075))+tail;
}
fn driveRay(at:u32,p:vec3f,low:vec3f,keys:PointKey)->vec3f{
 var ray=(bank[at].xyz-p)+(bank[at+1].xyz-low);let cuts=vec3u(bank[at+2].xyz);
 for(var j=0u;j<3;j++){
   if(low[j]==0 || any(keys.axis[j]!=floatKey(p[j]))){ray[j]=driveDifference(cuts[j],keys.axis[j],ray[j]);}
 }return ray;
}
fn driveAngle(face:u32,p:vec3f,low:vec3f,n:vec3f,keys:PointKey)->f32{
 let size=u32(bank[face+2].x);var sum=0.0;var prev=face+3+4*(size-1);
 var a=(bank[prev].xyz-p)+(bank[prev+1].xyz-low);
 for(var j=0u;j<size;j++){
  let at=face+3+4*j;let b=(bank[at].xyz-p)+(bank[at+1].xyz-low);
  var c=cross(a,b);var cosine=dot(a,b);var r=length(c);
  let aa=dot(a,a);let bb=dot(b,b);
  if(r*r<=1e-8*aa*bb || min(aa,bb)<=1e-8*max(aa,bb)){
    let u=driveRay(prev,p,low,keys);let v=driveRay(at,p,low,keys);
    c=cross(select(v,u,aa<bb),bank[at+3].xyz);cosine=dot(u,v);r=length(c);
  }
  if(r>0){sum+=dot(n,c/r)*atan2(r,cosine);}a=b;prev=at;
 }
 return abs(sum)/6.28318530718;
}
struct DriveFlux { primary:vec3f, relay:vec3f, invariant:vec3f }
fn curvedArc(a:vec3f,b:vec3f,n:vec3f)->f32{
 let axis=cross(a,b);let r=length(axis);if(r==0){return 0;}
 return dot(n,axis/r)*atan2(r,dot(a,b));
}
fn curvedMass(face:u32,p:vec3f,low:vec3f,n:vec3f,keys:PointKey)->f32{
 let count=u32(bank[face+2].x);var a=driveRay(face+3+4*(count-1),p,low,keys);
 var leavingRay=vec3f(0);var enteringRay=vec3f(0);var clipped=false;var sum=0.0;
 for(var j=0u;j<count;j++){
   let b=driveRay(face+3+4*j,p,low,keys);let ha=dot(a,n);let hb=dot(b,n);
   if(ha>=0 && hb>=0){sum+=curvedArc(a,b,n);}
   else if((ha>=0)!=(hb>=0)){
     let edge=abs(hb)*a+abs(ha)*b;
     if(ha>=0){sum+=curvedArc(a,edge,n);leavingRay=edge;}
     else{sum+=curvedArc(edge,b,n);enteringRay=edge;}clipped=true;
   }a=b;
 }
 if(clipped){sum+=curvedArc(leavingRay,enteringRay,n);}
 return abs(sum)/6.28318530718;
}
fn drivePower(table:u32,id:u32,p:vec3f,n:vec3f,low:vec3f,keys:PointKey)->DriveFlux{
 let ls=item(table,id);var flux:DriveFlux;
 for(var j=0u;j<u32(bank[ls].x);j++){
  let pair=item(ls,j);let normal=bank[pair+1].xyz;let curved=bank[pair+1].w <= -2;
  if(!curved && dot(normal,n)<=0){continue;}
  let patches=u32(abs(bank[pair].w));var sum=0.0;
  let support=u32(max(0,bank[pair+1].w));var localDensity=0.0;var fullMass=1.0;
  if(support!=0){
   let donor=bank[support];let lamp=bank[support+1];let d=p-lamp.xyz;
   let v=d-dot(d,donor.xyz)*donor.xyz;
   let r2=dot(v,v)+donor.w*donor.w;localDensity=donor.w/(r2*sqrt(r2));fullMass=lamp.w;
  }
  for(var k=0u;k<u32(bank[patches].x);k++){
   let part=bank[item(patches,k)];let source=u32(part.x);
   if(driveSide(source,p,low,keys)<=0){continue;}
   if(curved){
     if(bank[pair+1].w< -2){sum+=curvedJoint(u32(-bank[pair+1].w-3),u32(part.w),p,low,n);}
     else{sum+=part.z*curvedMass(source,p,low,n,keys);}continue;
   }
   var remaining=driveAngle(source,p,low,normal,keys);let bodies=u32(part.y);
   for(var i=0u;i<u32(bank[bodies].x)&&remaining>0;i++){
    let ptr=item(bodies,i);let body=bank[ptr];
    if(body.x!=0){let d=p-bank[ptr+1].xyz;remaining-=min(1,body.y/max(dot(d,d),1e-30));continue;}
    var enter=0.0;var leave=0.0;let sheets=u32(body.y);
    for(var a=0u;a<u32(bank[sheets].x);a++){
     let f=item(sheets,a);let side=driveSide(f,p,low,keys);if(side==0){continue;}
     if(body.z<0 || (body.z>0 && side>0)){enter+=driveAngle(f,p,low,normal,keys);}
     else if(body.w>0 && side<0){leave+=driveAngle(f,p,low,normal,keys);}
    }
    remaining-=select(min(select(INF,enter,body.z>0),select(INF,leave,body.w>0)),enter,body.z<0);
   }
   let mass=max(0,remaining);var density=part.z;
   if(support!=0){density=mix(density,max(localDensity,part.w),min(1,mass/fullMass));}
   sum+=density*mass;
  }
  if(bank[pair+1].w<0){flux.invariant+=sum*bank[pair].xyz;}else if(bank[pair].w<0){flux.relay+=sum*bank[pair].xyz;}else{flux.primary+=sum*bank[pair].xyz;}
 }
 return flux;
}

fn driveResponse(table:u32,id:u32,p:vec3f,n:vec3f,low:vec3f,keys:PointKey,raw:vec3f,gain:vec3f,contactGainRGB:vec3f)->vec3f{
 if(table==0){return raw*gain;}
 let row=bank[table];
 if(row.x != -1 && all(raw==vec3f(0))){return raw;}
 if(row.x <= -2 && all(gain==vec3f(1)) && all(contactGainRGB==gain) && all(bank[u32(row.z)].xyz==vec3f(1))){return raw;}
 let flux=drivePower(select(u32(row.y),table,row.x>=0),id,p,n,low,keys);
 let original=flux.primary;
 if(row.x>=0){return max(vec3f(0),raw-original)*gain;}
 if(row.x <= -2){
   let reserved=min(raw,original);
   var invariant=vec3f(0);
   if(row.w>0){invariant=min(raw-reserved,fixedOpeningPower(id,p,n)+flux.invariant);}
   let free=raw-reserved-invariant;var freeGain=gain;
   if(row.x == -4){
     let share=reserved/select(vec3f(1),raw,raw>vec3f(0));
     freeGain=mix(gain,contactGainRGB,share);
   }
   if(row.x == -5){
     let share=min(free,flux.relay)/select(vec3f(1),free,free>vec3f(0));
     freeGain=mix(gain,contactGainRGB,share);
   }
   return free*freeGain + invariant*select(vec3f(1),bank[u32(row.z)].xyz,u32(row.w)==id+1u) + reserved*bank[u32(row.z)].xyz*select(vec3f(1),contactGainRGB,row.x == -3);
 }
 let next=drivePower(u32(row.z),id,p,n,low,keys).primary;
 let scale=select(vec3f(1),raw/select(vec3f(1),original,original>raw),original>raw);
 let free=max(vec3f(0),raw-original);
 if(all(gain==contactGainRGB)){return free*gain+scale*next;}
 let positive=raw>vec3f(0);let share=select(vec3f(0),1-free/select(vec3f(1),raw,positive),positive);
 return free*mix(gain,contactGainRGB,share)+scale*next;
}
