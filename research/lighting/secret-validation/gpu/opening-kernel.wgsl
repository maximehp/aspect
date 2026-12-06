// Thread 3's fusedMoment in a donor-local orthonormal frame. Its clipped
// rectangle has at most five vertices. Every pole uses the same boundary.
fn slatDet(a:vec2f,b:vec2f)->f32 { return a.x*b.y-a.y*b.x; }
fn jointPolygon(corners:array<vec2f,4>,sides:u32,h:f32,eye:vec2f,n:vec3f,depth:f32,poles:u32,poleCount:u32)->f32 {
 var points:array<vec2f,5>; var count=0u;
 for(var i=0u;i<sides;i++){
   let a=corners[i];let b=corners[(i+1u)%sides];let u=dot(a-eye,n.xy)+depth*n.z;let v=dot(b-eye,n.xy)+depth*n.z;
   if(u>=0){points[count]=a;count++;}
   if((u<0 && v>0)||(u>0 && v<0)){points[count]=a+(b-a)*(u/(u-v));count++;}
 }
 if(count<3u){return 0;}
 var total=0.0;
 for(var k=0u;k<poleCount;k++){
   let coeff=bank[poles+k];let center=eye*coeff.x;
   let h2=coeff.x*depth*depth+coeff.y*h*h+coeff.x*coeff.y*dot(eye,eye);let height=sqrt(h2);
   var rays:array<vec2f,5>;var radius:array<f32,5>;
   for(var i=0u;i<count;i++){let a=points[i]-center;rays[i]=a;radius[i]=sqrt(h2+dot(a,a));}
   var angle=0.0;
   for(var i=1u;i+1u<count;i++){
     let a=rays[0];let b=rays[i];let c=rays[i+1u];
     let den=radius[0]*radius[i]*radius[i+1u]+(h2+dot(a,b))*radius[i+1u]+(h2+dot(b,c))*radius[0]+(h2+dot(c,a))*radius[i];
     angle+=2*atan2(height*slatDet(points[i]-points[0],points[i+1u]-points[0]),den);
   }
   var e3=0.0;var e5=0.0;var affine=0.0;
   for(var i=0u;i<count;i++){
     let j=(i+1u)%count;let edge=points[j]-points[i];let len=length(edge);
     if(len==0){continue;}
     let tangent=edge/len;let outward=vec2f(tangent.y,-tangent.x);
     let side=dot(rays[i],outward);let b=h2+side*side;let t=dot(rays[i],tangent);let v=t+len;
     let z=t/radius[i];let w=v/radius[j];var diff=w-z;
     if(t*v>0){diff=len*b*(t+v)/(radius[i]*radius[j]*(v*radius[i]+t*radius[j]));}
     let i3=diff/b;let i5=diff*(1-(w*w+w*z+z*z)/3)/(b*b);
     e3+=side*i3;e5+=side*i5;affine+=dot(outward,n.xy)*i5;
   }
   let s5=(e3+angle/height)/(3*h2);let s7=(e5+3*s5)/(5*h2);
   total+=coeff.z*((dot(-coeff.y*eye,n.xy)+depth*n.z)*s7-affine/5);
 }
 return max(0,total)*abs(depth*h)/3.141592653589793;
}

fn curvedJoint(frame:u32,polygon:u32,p:vec3f,low:vec3f,n:vec3f)->f32 {
 let a=bank[frame];let b=bank[frame+1];let m=bank[frame+2];
 let rel=(p-bank[frame+3].xyz)+low;let depth=dot((bank[frame+4].xyz-p)-low,m.xyz);
 let eye=vec2f(dot(rel,a.xyz),dot(rel,b.xyz));let normal=vec3f(dot(n,a.xyz),dot(n,b.xyz),dot(n,m.xyz));
 let size=u32(bank[polygon].x);let first=bank[polygon+1].xy;var sum=0.0;
 for(var j=1u;j+1u<size;j++){
   let A=bank[polygon+1+j].xy;let B=bank[polygon+2+j].xy;
   let forward=slatDet(A-first,B-first)>=0;
   let corners=array<vec2f,4>(first,select(B,A,forward),select(A,B,forward),first);
   sum+=jointPolygon(corners,3u,abs(m.w),eye,normal,depth,u32(a.w),u32(b.w));
 }
 return sum;
}
