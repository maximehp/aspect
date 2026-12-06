fn signedValue(raw:vec3f,ptr:u32)->vec3f{
 let m=bank[ptr];let neg=max(-raw,vec3f(0));let peak=max(neg.x,max(neg.y,neg.z));
 return max(raw,vec3f(0))*m.xyz+select(neg,sqrt(neg*peak),m.w!=0)*bank[ptr+1].xyz;
}
fn solidValue(id:i32,p:vec3f,n:vec3f,pLow:vec3f)->vec4f{
 let s=shapes[u32(id)+u32(bank[0].z)];let q=1u+8u*u32(id);let info=u32(bank[q+3].x);
 if(info==0){return vec4f(0,0,0,-1);}
 let a=mat3x3f(s.u.xyz,s.v.xyz,s.n.xyz);var nn=n*a;let normalFrame=u32(bank[info].w);if(normalFrame!=0){nn=n*mat3x3f(bank[normalFrame].xyz,bank[normalFrame+1].xyz,bank[normalFrame+2].xyz);}let x=((p-s.center.xyz)+(pLow-s.centerLow.xyz))*a;let h=s.halfSize.xyz-s.halfSize.w;
 var code=0u;var power=1u;var curvedAxis:array<u32,3>;var freeAxis:array<u32,3>;var count=0u;var fc=0u;
 for(var k=0u;k<3;k++){if(abs(nn[k])>1e-7||h[k]==0){code+=power*select(1u,2u,nn[k]>=0);curvedAxis[count]=k;count++;}else{freeAxis[fc]=k;fc++;}power*=3;}
 let family=item(u32(bank[info].x),code);if(family==0){return vec4f(0,0,0,-1);}
 let first=item(family,0);if(bank[first+1].z!=0){return vec4f(0);}
 var uv:vec2f;
 if(count==1){uv=vec2f(x[freeAxis[0]]/h[freeAxis[0]],x[freeAxis[1]]/h[freeAxis[1]]);}
 else if(count==2){uv=vec2f(x[freeAxis[0]]/h[freeAxis[0]],1.273239544735*atan2(abs(nn[curvedAxis[1]]),abs(nn[curvedAxis[0]]))-1);}
 else{uv=vec2f(1.273239544735*atan2(abs(nn.y),abs(nn.x))-1,select(2*abs(nn.z)-1,1.273239544735*asin(min(1,abs(nn.z)))-1,bank[first+1].w!=0));}
 uv=clamp(uv,vec2f(-1),vec2f(1));
 for(var j=0u;j<u32(bank[family].x);j++){
   let c=item(family,j);let b=bank[c];let warp=bank[c+2].yzw;var material=uv;
   if(warp.z!=0 && uv.y>=warp.x && uv.y<=warp.y){
     let d=(uv.y-warp.x)/(warp.y-warp.x);let z=select(1-sqrt(max(0,1-d)),sqrt(max(0,d)),warp.z<0);
     material.y=warp.x+(warp.y-warp.x)*z;
   }var inside=true;
   for(var side=0u;side<4;side++){
     let sign=select(1.0,-1.0,side%2==1);let margin=sign*(material[side/2]-b[side]);let cut=u32(bank[c+3][side]);
     if(cut!=0 && abs(margin)<2e-5){
       if(sign*f32(planeSign(bank[cut],bank[cut+1],p,pLow))<0){inside=false;break;}
     }else if(margin<0){inside=false;break;}
   }if(!inside){continue;}
   let law=u32(bank[c+2].x);var raw:vec3f;
   if(law>0){raw=screenValue(law,p,n,uv);}else{raw=polynomial(u32(bank[c+1].x),clamp(coord(b,material),vec2f(-1),vec2f(1)),u32(bank[c+1].y));}
   let value=signedValue(raw*broadFaceGain(u32(bank[info].y),p,n),u32(bank[q].w));
   return vec4f(value*endGain(u32(bank[info].z),p,n),1);
 }return vec4f(0,0,0,-1);
}

fn broadFaceGain(ptr:u32,p:vec3f,n:vec3f)->vec3f{
 var gain=vec3f(0);var total=0.0;
 for(var i=0u;i<u32(bank[ptr].x);i++){
   let r=item(ptr,i);let a=bank[r];let b=bank[r+1];let ang=dot(n,b.xyz);if(ang<=0){continue;}
   let delta=a.xyz-p;let h=dot(delta,b.xyz);
   let x=dot(delta,bank[r+2].xyz);let y=dot(delta,bank[r+3].xyz);
   let v=(y-b.w)/h;let w=(y+b.w)/h;let mass=.5*(w/length(vec2f(1,w))-v/length(vec2f(1,v)));
   for(var j=0u;j<2u;j++){
     let u=(a.w+select(-x,x,j==1u))/h;
     let weight=ang*ang*max(0,.5-(phi(u,w)-phi(u,v))/mass);total+=weight;gain+=weight*bank[r+4+j].xyz;
   }
 }return 1+gain/max(1,total);
}
fn endGain(ptr:u32,p:vec3f,n:vec3f)->vec3f{
 var gain=vec3f(1);
 for(var i=0u;i<u32(bank[ptr].x);i++){
   let r=item(ptr,i);let a=bank[r];let b=bank[r+1];let angle=clamp(dot(n,b.xyz),0,1);
   if(angle==0){continue;}
   let delta=a.xyz-p;let gap=dot(b.xyz,delta)-a.w;let t=dot(bank[r+2].xyz,delta);
   let u=b.w-t;let v=b.w+t;
   let left=.5*(1-u/length(vec2f(u,gap)));let right=.5*(1-v/length(vec2f(v,gap)));
   gain+=angle*angle*(left*bank[r+3].xyz+(1-left-right)*bank[r+4].xyz+right*bank[r+5].xyz);
 }return max(gain,vec3f(0));
}
