// Cosine-projected area of the rounded donor above the receiver horizon.
// The source derivation is wall-study/finite-rounded-angle.mjs. Corner
// circles, tangent great circles, and the horizon close the angular boundary.
const TWO_PI:f32=6.283185307179586;
fn angularRoots(g:vec3f)->vec2f{
 let m=length(g.xy);
 if(m<1e-16 || abs(g.z)>m){return vec2f(-1);}
 // Apple Metal can evaluate atan2(y, -0) in the opposite quadrant.
 // On an axial circle constraint the phase is determined by the sign of y.
 var t=atan2(g.y,g.x);
 if(g.x==0){t=sign(g.y)*1.5707963267948966;}
 else if(g.y==0){t=select(0.0,3.141592653589793,g.x<0);}
 let a=acos(clamp(-g.z/m,-1,1));
 let r=vec2f(t-a,t+a);
 return r-TWO_PI*floor(r/TWO_PI);
}
struct Limb {count:u32,points:array<vec3f,40>}
fn circlePoint(v:vec3f,a:vec3f,b:vec3f,c:f32,s:f32,t:f32)->vec3f{
 return c*v+s*(a*cos(t)+b*sin(t));
}
fn massDetails(shape:Shape,p:vec3f,normal:vec3f)->vec3f{
 let frame=mat3x3f(shape.u.xyz,shape.v.xyz,shape.n.xyz);
 let C=(shape.center.xyz-p)*frame;let n=normal*frame;
 let R=shape.halfSize.w;let H=shape.halfSize.xyz-R;
 let d=dot(C,n);let spread=R+dot(H,abs(n));
 if(d+spread<=0){return vec3f(0);}
 if(length(max(vec3f(0),abs(C)-H))<R-1e-12){return vec3f(1,0,1);}
 let mixed=d<spread;
 let enabledAxis=H>vec3f(1e-12);
 var smallArea=0.0;var edgeArea=0.0;var limb:Limb;
 for(var j=0u;j<8u;j++){
   let bits=(vec3u(j)&vec3u(1,2,4))!=vec3u(0);
   if(any(bits&!enabledAxis)){continue;}
   let sides=select(vec3f(-1),vec3f(1),bits);
   let q=C+sides*H;let L=length(q);let s=R/L;
   let c=sqrt(max(0,(1-s)*(1+s)));
   if(c>0 && s>0){
     let v=q/L;let basis=select(vec3f(1,0,0),vec3f(0,0,1),abs(v.z)<.8);
     let a=normalize(cross(basis,v));let b=cross(v,a);
     let horizon=vec3f(s*dot(n,a),s*dot(n,b),c*dot(n,v));
     var cuts:array<f32,10>;cuts[0]=0;cuts[1]=TWO_PI;var count=2u;
     for(var axis=0u;axis<4;axis++){
       var g=horizon;
       if(axis<3){if(!enabledAxis[axis]){continue;}g=sides[axis]*vec3f(c*a[axis],c*b[axis],-s*v[axis]);}
       else if(!mixed){continue;}
       let roots=angularRoots(g);if(roots.x<0){continue;}
       for(var h=0u;h<2;h++){
         let r=roots[h];var k=count;
         while(k>0){if(cuts[k-1]<=r){break;}cuts[k]=cuts[k-1];k--;}
         cuts[k]=r;count++;
         if(axis==3){
           let outside=(c*(a*cos(r)+b*sin(r))-s*v)*sides;
           if(!any(enabledAxis&(outside<vec3f(-1e-10)))){
             limb.points[limb.count]=circlePoint(v,a,b,c,s,r);limb.count++;
           }
         }
       }
     }
     for(var k=1u;k<count;k++){
       let l=cuts[k-1];let r=cuts[k];let m=.5*(l+r);
       let cs=cos(m);let sn=sin(m);
       let allowed=!any(enabledAxis&((c*(a*cs+b*sn)-s*v)*sides<vec3f(0))) && (!mixed||dot(horizon,vec3f(cs,sn,1))>=0);
       if(r-l<1e-14||!allowed){continue;}
       
       smallArea+=s*s*(r-l)*dot(n,v)-s*c*((sin(r)-sin(l))*dot(n,a)+(cos(l)-cos(r))*dot(n,b));
     }
   }
   for(var k=0u;k<3;k++){
     if(bits[k]||!enabledAxis[k]){continue;}
     let a=(k+1)%3;let b=(k+2)%3;let h=length(vec2f(q[a],q[b]));if(h<=R){continue;}
     let t=sqrt(max(0,(h-R)*(h+R)));
     for(var side=-1;side<=1;side+=2){
       let z=f32(side)*t;
       var m=vec3f(0);m[a]=(-R*q[a]-z*q[b])/(h*h);m[b]=(-R*q[b]+z*q[a])/(h*h);
       if(any(enabledAxis&(m*sides<vec3f(-1e-13)))){continue;}
       var end=q;end[k]+=2*H[k];var u=normalize(q+R*m);var v=normalize(end+R*m);
       if(dot(cross(u,v),m)>0){let tmp=u;u=v;v=tmp;}
       if(mixed){
         let x=dot(n,u);let y=dot(n,v);if(x<0&&y<0){continue;}
         if((x<0)!=(y<0)){
           let cut=normalize(abs(y)*u+abs(x)*v);limb.points[limb.count]=cut;limb.count++;
           if(x<0){u=cut;}else{v=cut;}
         }
       }
       let nv=cross(u,v);let len=length(nv);if(len>1e-15){edgeArea+=dot(n,nv)*atan2(len,dot(u,v))/len;}
     }
   }
 }
 // The largest angular separation lies between the two horizon endpoints.
 var horizonArc=0.0;
 for(var i=0u;i<limb.count;i++){for(var j=i+1;j<limb.count;j++){
   let u=limb.points[i];let v=limb.points[j];horizonArc=max(horizonArc,atan2(length(cross(u,v)),dot(u,v)));
 }}
 return vec3f(smallArea,edgeArea,smallArea+edgeArea+horizonArc*dot(n,n))/TWO_PI;
}

fn roundMass(shape:Shape,p:vec3f,normal:vec3f)->f32{return massDetails(shape,p,normal).z;}
