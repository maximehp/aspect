// Base-4096 fixed coordinates keep four fractional limbs for ambiguous axial
// primary hits. Products use signed integer accumulation before comparing signs.
struct Fixed { v:array<i32,5> }
struct WideRay { d:array<Fixed,3>, eye:array<Fixed,3> }
fn scalarDigits(x:f32)->Fixed{
 var a:Fixed;var r=x;
 for(var j=4;j>=0;j--){let q=trunc(r);a.v[j]=i32(q);r=(r-q)*4096;}
 return a;
}
fn combine(a:Fixed,b:Fixed,m:i32)->Fixed{
 var c:Fixed;var carry=0;
 for(var i=0;i<4;i++){let x=a.v[i]+b.v[i]*m+carry;carry=x>>12;c.v[i]=x&4095;}
 c.v[4]=a.v[4]+b.v[4]*m+carry;return c;
}
fn wide(x:f32,lo:f32)->Fixed{return combine(scalarDigits(x),scalarDigits(lo),1);}
fn wideRay(ix:vec2u)->WideRay{
 var q:WideRay;let xy=vec2i(ix)*2+1-vec2i(view.size.xy);
 for(var k=0u;k<3;k++){
   q.eye[k]=wide(view.eye[k],view.eyeLow[k]);
   let p=wide(view.forward[k],view.forwardLow[k]);
   let dx=wide(.5*view.right[k],.5*view.rightLow[k]);
   let dy=wide(.5*view.up[k],.5*view.upLow[k]);
   q.d[k]=combine(combine(p,dx,xy.x),dy,-xy.y);
 }return q;
}
// Sign of a*b-c*d. A high digit can be zero with lower nonzero digits.
fn detSign(a:Fixed,b:Fixed,c:Fixed,d:Fixed)->i32{
 var carry=0;var nonzero=false;
 for(var k=0;k<=8;k++){
   var value=carry;
   for(var j=max(0,k-4);j<=min(k,4);j++){value+=a.v[j]*b.v[k-j]-c.v[j]*d.v[k-j];}
   if(k==8){if(value<0){return -1;}return i32(value>0||nonzero);}
   nonzero=nonzero||(value&4095)!=0;carry=value>>12;
 }return 0;
}
fn planeOffset(s:Shape,k:u32,w:WideRay)->Fixed{
 return combine(wide(s.center[k],s.centerLow[k]),w.eye[k],-1);
}
fn insideWide(s:Shape,ray:WideRay,k:u32)->bool{
 let offset=planeOffset(s,k,ray);
 for(var j=0;j<2;j++){
   let e=select(s.edgeU,s.edgeV,j>0);let l=select(s.edgeULow,s.edgeVLow,j>0);let a=u32(e.x);
   for(var i=1u;i<=2;i++){
     let bound=combine(wide(e[i],l[i]),ray.eye[a],-1);
     let sign=detSign(offset,ray.d[a],bound,ray.d[k]);
     let up=ray.d[k].v[4]>=0;
     if(select(-sign,sign,up)*select(-1,1,i==1u)<0){return false;}
   }
 }return true;
}
fn nearerWide(s:Shape,other:Shape,r:WideRay)->bool{
 let k=u32(s.centerLow.w);let j=u32(other.centerLow.w);
 let det=detSign(planeOffset(s,k,r),r.d[j],planeOffset(other,j,r),r.d[k]);
 return select(det>0,det<0,(r.d[k].v[4]>=0)==(r.d[j].v[4]>=0));
}

// Compare a stored tangent plane with a surface point near a silhouette.
// Integer products retain the low parts of its compiled coefficients.
fn planeSign(hi:vec4f,lo:vec4f,p:vec3f,pLow:vec3f)->i32{
 var coefficients:array<Fixed,4>;var position:array<Fixed,4>;
 let h=vec4f(p,1);
 for(var i=0;i<4;i++){coefficients[i]=wide(hi[i],lo[i]);position[i]=wide(h[i],vec4f(pLow,0)[i]);}
 var carry=0;var remainder=false;
 for(var k=0;k<=8;k++){
   var value=carry;
   for(var j=max(0,k-4);j<=min(k,4);j++){
     for(var i=0;i<4;i++){value+=coefficients[i].v[j]*position[i].v[k-j];}
   }
   if(k==8){if(value<0){return -1;}return i32(value>0||remainder);}
   remainder=remainder||(value&4095)!=0;carry=value>>12;
 }return 0;
}
fn outsideLampHull(owner:u32,p:vec3f,anchor:bool)->bool{
 var start=u32(bank[1u+8u*owner+3u].z);let live=u32(bank[0].w);
 if(!anchor&&live>0){start=u32(bank[live+2+owner].y);}let pp=vec4f(p,1);
 for(var j=0u;j<u32(bank[start].x);j++){
   let id=start+1u+2u*j;let h=bank[id];let z=dot(h,pp);
   let guard=2e-6*dot(abs(h),abs(pp));
   if(z>guard){return true;}
   if(z>=-guard && planeSign(h,bank[id+1],p,vec3f(0))>0){return true;}
 }
 return false;
}

// Multiply two base-4096 fixed coordinates. Retain the four fractional limbs
// only after full integer carry propagation. Compensated local coordinates
// keep a long camera ray from erasing the position on a small rounded shoulder.
fn fixedProduct(a:Fixed,b:Fixed)->Fixed{
 var c:Fixed;var carry=0;
 for(var k=0;k<=8;k++){
   var sum=carry;
   for(var j=max(0,k-4);j<=min(k,4);j++){sum+=a.v[j]*b.v[k-j];}
   carry=sum>>12;
   if(k>=4){c.v[k-4]=select(sum&4095,sum,k==8);}
 }return c;
}
fn asFloat(a:Fixed)->f32{
 var q=a;let negative=q.v[4]<0;
 if(negative){var zero:Fixed;q=combine(zero,a,-1);}
 var s=f32(q.v[0]);for(var j=1;j<5;j++){s=s/4096+f32(q.v[j]);}
 return select(s,-s,negative);
}
fn accuratePoint(ray:WideRay,t:Fixed)->vec3f{
 var p:vec3f;
 for(var j=0u;j<3;j++){p[j]=asFloat(combine(ray.eye[j],fixedProduct(ray.d[j],t),1));}
 return p;
}
fn localWide(s:Shape,ray:WideRay,t:f32)->mat2x3f{
 let axes=array<vec3f,3>(s.u.xyz,s.v.xyz,s.n.xyz);
 let low=array<vec3f,3>(s.edgeU.xyz,s.edgeV.xyz,s.edgeULow.xyz);
 var pos:vec3f;var direction:vec3f;let time=scalarDigits(t);
 var delta:array<Fixed,3>;
 for(var k=0u;k<3;k++){
   let offset=combine(ray.eye[k],wide(s.center[k],s.centerLow[k]),-1);
   delta[k]=combine(offset,fixedProduct(ray.d[k],time),1);
 }
 for(var i=0u;i<3;i++){
   var o:Fixed;var d:Fixed;
   for(var k=0u;k<3;k++){
     let axis=wide(axes[i][k],low[i][k]);
     o=combine(o,fixedProduct(axis,delta[k]),1);d=combine(d,fixedProduct(axis,ray.d[k]),1);
   }
   pos[i]=asFloat(o);direction[i]=asFloat(d);
 }return mat2x3f(pos,direction);
}

// For an oblique finite sheet, compare its two material coordinates with
// both endpoints in homogeneous form. This avoids dividing a near-edge hit.
fn wideDot(x:array<Fixed,3>,hi:vec3f,lo:vec3f)->Fixed{
 var total:Fixed;
 for(var k=0u;k<3;k++){total=combine(total,fixedProduct(x[k],wide(hi[k],lo[k])),1);}
 return total;
}
// Recover the low part of the primary intersection time before computing the
// world-space receiver used by the shadow and continuous material functions.
fn obliqueTime(s:Shape,ray:WideRay)->Fixed{
 var delta:array<Fixed,3>;
 for(var k=0u;k<3;k++){delta[k]=planeOffset(s,k,ray);}
 let a=wideDot(delta,s.n.xyz,s.halfSize.xyz);
 let b=wideDot(ray.d,s.n.xyz,s.halfSize.xyz);
 let denominator=asFloat(b);let t=asFloat(a)/denominator;
 let residual=combine(a,fixedProduct(b,scalarDigits(t)),-1);
 return wide(t,asFloat(residual)/denominator);
}
fn insideOblique(s:Shape,r:WideRay)->bool{
 var origin:array<Fixed,3>;
 for(var k=0u;k<3;k++){origin[k]=combine(r.eye[k],wide(s.center[k],s.centerLow[k]),-1);}
 let a=wideDot(origin,s.n.xyz,s.halfSize.xyz);
 let b=wideDot(r.d,s.n.xyz,s.halfSize.xyz);
 let orientation=select(-1,1,b.v[4]>=0);let one=scalarDigits(1);
 for(var k=0u;k<2;k++){
   let u=select(s.u.xyz,s.v.xyz,k==1);let low=select(s.edgeU.xyz,s.edgeV.xyz,k==1);
   let c=wideDot(origin,u,low);let d=wideDot(r.d,u,low);
   if(orientation*detSign(combine(c,one,-1),b,a,d)>0 || orientation*detSign(combine(c,one,1),b,a,d)<0){return false;}
 }
 return true;
}
