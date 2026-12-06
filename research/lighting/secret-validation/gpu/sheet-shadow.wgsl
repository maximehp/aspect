// Decompose the ordered input key as a signed significand times 256^offset.
// Its shifted significand uses at most 60 bits. Even subnormals have a finite
// byte expansion. The fourth homogeneous coordinate is one.
struct Octets {lo:u32,hi:u32,offset:i32,sgn:i32}
fn octets(key:vec4u)->Octets{
 var high=(key.x<<16)|key.y;var low=(key.z<<16)|key.w;var sgn=1;
 if((high>>31)==0){high=~high;low=~low;sgn=-1;}
 let e=(high>>20)&2047u;high=(high&0xfffffu)|select(0u,0x100000u,e!=0);
 if((high|low)==0){return Octets(0,0,0,0);}
 let shift=i32(max(1u,e))-1075;let k=u32(shift&7);
 if(k!=0){high=(high<<k)|(low>>(32u-k));low<<=k;}
 return Octets(low,high,shift>>3,sgn);
}
fn exactShadowSign(at:u32,size:i32,keys:PointKey)->i32{
 var pos=array<Octets,4>(octets(keys.axis[0]),octets(keys.axis[1]),octets(keys.axis[2]),Octets(1,0,0,1));
 var first=0;var last=0;
 for(var k=0u;k<3;k++){if(pos[k].sgn!=0){first=min(first,pos[k].offset);last=max(last,pos[k].offset+7);}}
 var carry=0;var remainder=false;
 for(var column=first;column<last+size;column++){
   var z=carry;
   for(var k=0u;k<4;k++){
     let x=pos[k];if(x.sgn==0){continue;}
     let a=column-x.offset;
     for(var j=max(0,a-size+1);j<=min(7,a);j++){
       let word=select(x.lo,x.hi,j>=4);
       let digit=i32((word>>u32(8*(j&3)))&255u);
       z+=i32(bank[at+u32(a-j)][k])*digit*x.sgn;
     }
   }
   remainder=remainder||(z&255)!=0;carry=z>>8;
 }
 if(carry<0){return -1;}return i32(carry>0||remainder);
}
fn affineSign(at:u32,h:vec4f,keys:PointKey)->i32{
 let coeff=bank[at];let spec=bank[at+1];
 let v=dot(coeff,h);let err=2e-6*dot(abs(coeff),abs(h))+1e-36*max(1.0,length(h.xyz));
   var z=i32(sign(v));
   if(abs(v)<=err){
     if(spec.y>0){
       let key=keys.axis[u32(spec.y)-1];let cut=vec4u(bank[at+2]);
       z=i32(spec.w);
       if(any(key!=cut)){z=select(i32(spec.z),-i32(spec.z),below(key,cut));}
     }else{z=exactShadowSign(at+2,i32(spec.z),keys);}
   }
 return z;
}
fn sheetShades(start:u32,p:vec3f,keys:PointKey)->bool{
 let h=vec4f(p,1);
 for(var j=0u;j<u32(bank[start].x);j++){
   let at=item(start,j);let spec=bank[at+1];let z=affineSign(at,h,keys);
   if(select(select(z<0,z<=0,spec.x==1),z!=0,spec.x==0)){return false;}
 }return true;
}
