// A rectangle clipped by the horizon, the screen plane, and four silhouette
// planes has at most ten vertices. Its angular moments are finite edge sums.
struct AngularPolygon {points:array<vec3f,10>,count:u32}
struct Moments {value:array<f32,10>}
fn cropAngular(poly:AngularPolygon,n:vec3f,offset:f32)->AngularPolygon{
 var result:AngularPolygon;
 for(var i=0u;i<poly.count;i++){
   let a=poly.points[i];let b=poly.points[(i+1)%poly.count];
   let u=dot(a,n)-offset;let v=dot(b,n)-offset;
   if(u>=0){result.points[result.count]=a;result.count++;}
   if((u>0&&v<0)||(u<0&&v>0)){
     var cut=a+(b-a)*(u/(u-v));
     // On an axial horizon this coordinate is known exactly. Interpolation
     // can otherwise invent a sliver along an exactly coincident screen edge.
     if(n.y==0 && n.z==0){cut.x=offset/n.x;}
     else if(n.x==0 && n.z==0){cut.y=offset/n.y;}
     else if(n.x==0 && n.y==0){cut.z=offset/n.z;}
     result.points[result.count]=cut;result.count++;
   }
 }return result;
}
fn angularRect(face:u32,p:vec3f)->AngularPolygon{
 var poly:AngularPolygon;poly.count=4;
 for(var k=0u;k<4;k++){poly.points[k]=bank[face+2+k].xyz-p;}
 return poly;
}
fn angularMoments(poly:AngularPolygon,n:vec3f,order:u32)->Moments{
 var out:Moments;if(poly.count<3){return out;}
 var vArea=vec3f(0);var solidAngle=0.0;var flux=vec3f(0);
 var boundary=mat3x3f(vec3f(0),vec3f(0),vec3f(0));
 for(var i=0u;i<poly.count;i++){
   let u=normalize(poly.points[i]);let v=normalize(poly.points[(i+1)%poly.count]);
   let axis=cross(u,v);let sn=length(axis);if(sn==0){continue;}
   let cs=dot(u,v);let theta=atan2(sn,cs);let k=axis/sn;vArea+=.5*theta*k;
   if(order==0){continue;}
   let t=cross(k,u);let I=u*sn+t*(1-cs);
   let sumCos=select(1+cs,.5*dot(u+v,u+v),cs<0);
   solidAngle+=2*atan2(dot(n,axis),sumCos+dot(n,u)+dot(n,v));flux+=k*dot(n,I)+I*dot(n,k);
   if(order<2){continue;}
   let a=(theta+sn*cs)*.5;let c=(theta-sn*cs)*.5;let b=sn*sn*.5;
   let au=a*u+b*t;let bt=b*u+c*t;
   let C=mat3x3f(u.x*au+t.x*bt,u.y*au+t.y*bt,u.z*au+t.z*bt);
   let row=C*n;let z=dot(n,k);
   for(var j=0u;j<3;j++){boundary[j]+=z*C[j]+k[j]*row+row[j]*k;}
 }
 let z=dot(n,vArea);let signedPi=sign(z)/3.14159265359;out.value[0]=abs(z)/3.14159265359;
 if(order>0){
   let first=(n*solidAngle/3+flux/6)*signedPi;
   for(var i=0u;i<3;i++){out.value[1+i]=first[i];}
 }
 if(order==2){
   let ii=array<u32,6>(0,1,2,0,0,1);let jj=array<u32,6>(0,1,2,1,2,2);
   for(var a=0u;a<6;a++){
     let i=ii[a];let j=jj[a];
     out.value[4+a]=(2*(n[i]*vArea[j]+n[j]*vArea[i]+select(0.0,z,i==j))+boundary[i][j])*signedPi/12;
   }
 }return out;
}
fn visibleSector(donor:u32,screen:u32,p:vec3f,n:vec3f,order:u32)->Moments{
 if(dot(bank[donor].xyz-p,bank[donor+1].xyz)==0){var empty:Moments;return empty;}
 let forward=cropAngular(angularRect(donor,p),n,0);var mass=angularMoments(forward,n,order);
 let toward=bank[screen].xyz-p;let normal=bank[screen+1].xyz;let h=dot(toward,normal);
 if(h==0||forward.count<3){return mass;}
 var blocked=cropAngular(forward,sign(h)*normal,abs(h));let edges=angularRect(screen,p);
 for(var i=0u;i<4 && blocked.count>2;i++){
   let a=cross(edges.points[i],edges.points[(i+1)%4]);blocked=cropAngular(blocked,select(-a,a,dot(a,toward)>=0),0);
 }
 let part=angularMoments(blocked,n,order);
 for(var j=0u;j<10;j++){mass.value[j]-=part.value[j];}
 return mass;
}
fn hemisphere(n:vec3f)->Moments{
 var m:Moments;m.value[0]=1;
 for(var i=0u;i<3;i++){m.value[1+i]=2*n[i]/3;m.value[4+i]=(1+n[i]*n[i])*.25;}
 m.value[7]=n.x*n.y*.25;m.value[8]=n.x*n.z*.25;m.value[9]=n.y*n.z*.25;return m;
}
fn bernstein(x:f32,degree:u32)->array<f32,9>{
 var values:array<f32,9>;values[0]=1;
 for(var j=1u;j<=degree;j++){
   for(var k=j;k>0;k--){values[k]=(1-x)*values[k]+x*values[k-1];}values[0]*=1-x;
 }return values;
}
fn screenValue(law:u32,p:vec3f,n:vec3f,uv:vec2f)->vec3f{
 let spec=vec4u(bank[law+1]);let argument=.5*(1+coord(bank[law],uv));
 var mass:array<Moments,3>;
 mass[0]=visibleSector(spec.x,spec.y,p,n,spec.z);mass[1]=visibleSector(spec.y,spec.x,p,n,spec.z);
 mass[2]=hemisphere(n);
 for(var i=0u;i<10;i++){mass[2].value[i]-=mass[0].value[i]+mass[1].value[i];}
 var rgb=vec3f(0);
 for(var sector=0u;sector<3;sector++){
   let material=item(spec.w,sector);let dim=vec4u(bank[material]);let f=bank[material+1];var ptr=u32(f.y);
   var eta=0.0;if(dim.z!=0&&f.x>0){eta=log(1+max(0,mass[1].value[0])/f.x)/log(1+1/f.x);}
   let A=bernstein(argument.x,dim.x);let B=bernstein(argument.y,dim.y);let E=bernstein(eta,dim.z);
   for(var i=0u;i<=dim.x;i++){for(var j=0u;j<=dim.y;j++){for(var k=0u;k<=dim.z;k++){
     let weight=A[i]*B[j]*E[k];
     for(var c=0u;c<dim.w;c++){rgb+=weight*mass[sector].value[c]*bank[ptr].xyz;ptr++;}
   }}}
 }return rgb;
}
