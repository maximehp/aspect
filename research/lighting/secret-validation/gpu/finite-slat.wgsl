fn slatInterval(at:u32,z:f32,u:f32,l:f32,r:f32)->vec2f{
 let s=bank[at];let t=bank[at+1];let c=array<vec2f,4>(s.xy,s.zw,t.xy,t.zw);
 var a=INF;var b=-INF;var front=0;
 for(var j=0u;j<4;j++){if(c[j].x>z){
   let q=u+(c[j].y-u)*(1-z)/(c[j].x-z);a=min(a,q);b=max(b,q);front++;
 }}
 if(front==0){return vec2f(r,l);}
 if(front<4){for(var k=0u;k<4;k++){
    let i=array<u32,4>(0,0,1,2)[k];let j=array<u32,4>(1,2,3,3)[k];
    if((c[i].x>z)==(c[j].x>z)){continue;}
    let h=c[i].y+(c[j].y-c[i].y)*(z-c[i].x)/(c[j].x-c[i].x);
    if(h<u){a=-INF;}if(h>u){b=INF;}
 }}
 return vec2f(max(l,a),min(r,b));
}
fn fluxPrimitive(h:f32,x:f32,y:f32)->f32{return atan2(x*y,h*length(vec3f(x,y,h)));}
fn slatArea(h:f32,x:vec2f,y:vec2f)->f32{
 return fluxPrimitive(h,x.y,y.y)-fluxPrimitive(h,x.x,y.y)-fluxPrimitive(h,x.y,y.x)+fluxPrimitive(h,x.x,y.x);
}
fn lampLine(x:f32,y:vec2f,h:f32)->f32{
 let den=length(vec2f(h,x));return h*(asinh(y.y/den)-asinh(y.x/den));
}
fn receivedSegment(x:vec2f,y:vec2f,h:f32,eye:vec2f,n:vec3f,depth:f32,d:f32)->f32{
 if(y.y<=y.x){return 0;}
 if(slat_pole_count!=0u){
   let corners=array<vec2f,4>(vec2f(x.x,y.x),vec2f(x.y,y.x),vec2f(x.y,y.y),vec2f(x.x,y.y));
   return (0.5*d*d)*jointPolygon(corners,4u,h,eye,n,depth,slat_poles,slat_pole_count);
 }
 let omega=slatArea(h,x,y);if(omega<=0){return 0;}
 let mx=clamp((lampLine(x.x,y,h)-lampLine(x.y,y,h))/omega,x.x,x.y);
 let my=clamp((lampLine(y.x,x,h)-lampLine(y.y,x,h))/omega,y.x,y.y);
 let xy=vec2f(mx,my)-eye;let r2=dot(xy,xy)+depth*depth;
 let kernel=max(0,dot(n,vec3f(xy,depth)))*abs(depth)*d*d/(r2*r2);
 return omega*min(max(1,d*d/(depth*depth)),kernel)/6.28318530718;
}
fn slatWeights(p:vec3f,normal:vec3f,receiver:bool,owner:u32)->vec2f{
 let c=bank[slat_profile];let n=bank[slat_profile+1];let l=bank[slat_profile+2];
 let depth=dot(p-c.xyz,n.xyz);let exterior=depth*n.w>=0;
 if(exterior && (slat_exterior==0u || depth/c.w>=1)){return vec2f(0);}
 let a=bank[slat_profile+3];let b=bank[slat_profile+4];
 let relative=p-l.xyz;let eye=vec2f(dot(relative,a.xyz),dot(relative,b.xyz));let to=c.xyz-p;
 let bounds=bank[slat_profile+5];var lo=bounds.xz;var hi=bounds.yw;
 if(!exterior){
   let t=1-c.w/depth;let mid=eye+t*vec2f(dot(to,a.xyz),dot(to,b.xyz));let spanWidth=t*vec2f(a.w,b.w);
   lo=max(mid-spanWidth,lo);hi=min(mid+spanWidth,hi);
 }
 if(any(hi<=lo)){return vec2f(0);}
 let header=vec3u(bank[slat_selectors].xyz);let j=header.x;let k=1u-j;
 var cuts:array<vec4f,slat_slats>;var count=0u;
 var xs:array<f32,slat_bands>;xs[0]=lo[k];xs[1]=hi[k];var num=2u;
 var at=slat_families;let z=depth/c.w;
 for(var i=0u;i<header.z;i++){
   let size=u32(bank[at].x);let span=slatInterval(at+1,z,eye[k],lo[k],hi[k]);at+=3;
   if(span.y>span.x){
     let prior=count;
     for(var m=0u;m<size;m++){
       let cut=at+slat_cut_rows*m;
       if(slat_exterior!=0u && u32(bank[cut+2].x)==owner){continue;}
       let y=slatInterval(cut,z,eye[j],lo[j],hi[j]);if(y.y<=y.x){continue;}
       var slot=count;
       while(slot>0u){if(cuts[slot-1].z<=y.x){break;}cuts[slot]=cuts[slot-1];slot--;}
       cuts[slot]=vec4f(span,y);count++;
     }
     // An empty family cannot divide the lamp moment used for a visible segment.
     if(count>prior){xs[num]=span.x;xs[num+1]=span.y;num+=2;}
   }
   at+=slat_cut_rows*size;
 }
 for(var i=1u;i<num;i++){
   let x=xs[i];var t=i;while(t>0u){if(xs[t-1]<=x){break;}xs[t]=xs[t-1];t--;}xs[t]=x;
 }
 let axes=array<vec3f,2>(a.xyz,b.xyz);
 let localN=vec3f(dot(normal,axes[k]),dot(normal,axes[j]),dot(normal,n.xyz));
 let localEye=vec2f(eye[k],eye[j]);var received=vec2f(0);var shadow=0.0;
 for(var i=1u;i<num;i++){
   let x=vec2f(xs[i-1],xs[i]);if(x.y<=x.x){continue;}
   var y=vec2f(0);var started=false;var start=lo[j];
   for(var t=0u;t<count;t++){
     let e=cuts[t];if(e.x>=x.y||e.y<=x.x){continue;}
     if(!started||e.z>y.y){if(started){
       if(receiver) {
         received+=vec2f(receivedSegment(x,vec2f(start,y.x),l.w,localEye,localN,c.w-depth,c.w),
                         receivedSegment(x,y,l.w,localEye,localN,c.w-depth,c.w));start=y.y;
       }else{shadow+=slatArea(l.w,x,y);}
     }y=e.zw;started=true;}
     else{y.y=max(y.y,e.w);}
   }
   if(started){
       if(receiver) {
         received+=vec2f(receivedSegment(x,vec2f(start,y.x),l.w,localEye,localN,c.w-depth,c.w),
                         receivedSegment(x,y,l.w,localEye,localN,c.w-depth,c.w));start=y.y;
       }else{shadow+=slatArea(l.w,x,y);}
     }
   if(receiver){received.x+=receivedSegment(x,vec2f(start,hi[j]),l.w,localEye,localN,c.w-depth,c.w);}
 }
 if(receiver){return received;}
 let clear=clamp(slatArea(l.w,vec2f(lo.x,hi.x),vec2f(lo.y,hi.y))/6.28318530718,0,1);
 let lost=clamp(shadow/6.28318530718,0,clear);
 return vec2f(clear-lost,lost);
}
fn finiteSlatField(id:i32,p:vec3f,n:vec3f,originalField:vec4f)->vec4f{
 let side=2u*u32(id)+u32(dot(shapes[id].n.xyz,n)<=0);
 if(side>=u32(bank[slat_selectors].y)){return originalField;}
 let m=item(slat_selectors,side);if(m==0u){return originalField;}
 let i=slat_gains+2u*(m-1u);
 let w=slatWeights(p,n,slat_component!=0u,u32(id));
 if(slat_component==2u){
   let start=slat_gains+3u*(m-1u);
   let fraction=select(0.0,w.x/(w.x+w.y),w.x>0.0);
   return vec4f(originalField.xyz+min(originalField.xyz,w.x*bank[start+2].xyz)*mix(bank[start+1].xyz,bank[start].xyz,fraction),originalField.w);
 }
 if(slat_component!=0u){
   let exterior=min(originalField.xyz,w.x*bank[i+1].xyz);
   return vec4f(originalField.xyz+exterior*bank[i].xyz,originalField.w);
 }
 return vec4f(originalField.xyz*(1+w.x*bank[i].xyz+w.y*bank[i+1].xyz),originalField.w);
}
